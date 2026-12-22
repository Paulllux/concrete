// General tumble of a ring about two axes, also with a boolean operation between two such sweeps. The envelope
// consists of two contact sheets (the points with n.v = 0 on the tube) and the end caps at the start and end position.
// The general bounding (sweep/trim.cpp) cuts them against each other and keeps what lies on the boundary of the
// result.
//
// A singular contact point, where the velocity of the center circle has no normal component, is blown up: around that
// point in (u,t) the patches run in polar coordinates, the pole itself is an arc of the tube circle.
#include "sweep/motion_depth.h"
#include "sweep/trim.h"
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <memory>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
struct RingTrack {
    V3 A,B,z,n,c,x,y;
    double R,r,v,w,a,b;
    // Velocity D of the point of the center circle in the intermediate position (before the second rotation), with d =
    // D.e and l = D.z.
    struct Position {V3 p,e;double d,l;};
    Position orientation(double u,double t) const {
        auto h=roll(c-A,z,v*t);
        auto e=on_circle(u,x,y);
        auto p=A+h+R*e-B;
        auto D=v*cross(z,h)+w*cross(n,p);
        return {p,e,dot(D,e),dot(D,z)};
    }
    // Derivatives of (d, l) with respect to u and t: [[d_u, d_t], [l_u, l_t]].
    std::array<double,4> jacobi(double u,double t) const {
        auto h=roll(c-A,z,v*t);
        const auto cu=dmath::sincos(u);
        auto e=cu.c*x+cu.s*y,eu=-cu.s*x+cu.c*y;
        auto p=A+h+R*e-B;
        auto D=v*cross(z,h)+w*cross(n,p);
        auto Du=w*cross(n,R*eu);
        auto ht=v*cross(z,h);
        auto Dt=v*cross(z,ht)+w*cross(n,ht);
        return {dot(Du,e)+dot(D,eu),dot(Dt,e),dot(Du,z),dot(Dt,z)};
    }
    // Blown-up position around a singular point c (d = l = 0): the point c + s w, with (d, l) replaced by (d, l)/s,
    // also at s = 0 (J w). Close to c (d,l)/s loses digits (division of a small, rounded value): there (d,l)(c + s
    // w)/s is the mean of J(c + x s w) w over x in [0,1], with four-point Gauss-Legendre (error of order s^8).
    Position inflated(double cu,double ct,double wu,double wt,double s) const {
        constexpr double s1=1e-2;
        auto st=orientation(cu+s*wu,ct+s*wt);
        if(s>=s1) {st.d/=s;st.l/=s;return st;}
        static const double x[4]={.5-.5*.8611363115940526,.5-.5*.3399810435848563,.5+.5*.3399810435848563,.5+.5*.8611363115940526};
        static const double g[4]={.5*.3478548451374538,.5*.6521451548625461,.5*.6521451548625461,.5*.3478548451374538};
        double d=0,l=0;
        for(int k=0;k<4;++k) {
            auto J=jacobi(cu+x[k]*s*wu,ct+x[k]*s*wt);
            d+=g[k]*(J[0]*wu+J[1]*wt);
            l+=g[k]*(J[2]*wu+J[3]*wt);
        }
        st.d=d;
        st.l=l;
        return st;
    }
    V3 world(V3 q,double t) const {return B+roll(q,n,w*t);}
    V3 direction(V3 q,double t) const {return roll(q,n,w*t);}
    // point on the tube circle at angle psi from the direction (l,-d)/m
    V3 tube(const Position& s,double cu,double su,double t) const {
        // U=(l e - d z)/m and V=(d e + l z)/m; cu,su are cos and sin of psi
        double m=dmath::hypot(s.d,s.l);
        V3 U=(1/m)*(s.l*s.e-s.d*z),V=(1/m)*(s.d*s.e+s.l*z);
        return world(s.p+r*(cu*U+su*V),t);
    }
    V3 contact(int side,double u,double t) const {
        auto s=orientation(u,t);
        return tube(s,side,0,t);
    }
    V3 normal(int side,double u,double t) const {return normal(side,orientation(u,t),t);}
    V3 normal(int side,const Position& s,double t) const {
        double m=dmath::hypot(s.d,s.l);
        return direction((side/m)*(s.l*s.e-s.d*z),t);
    }
    // The ring at one moment: the turn back about the second axis and the way from A to the center.
    struct Moment {Turn back;V3 h;};
    Moment at(double t) const {return {Turn(n,-w*t),roll(c-A,z,v*t)};}
    double distance(const V3& p,const Moment& m) const {
        auto q=m.back(p-B)+B-A-m.h;
        double h=dot(z,q);
        return dmath::hypot(h,norm(q-h*z)-R)-r;
    }
    // Smallest distance over the whole motion (negative: inside a position), or a value below `enough` if the depth
    // lies below it.
    static constexpr int N=1024;
    std::vector<Moment> moments;   // at a+(b-a)*i/N
    double depth(const V3& p,double enough=-1e300) const {
        const double rounding=1e-11*(norm(p)+norm(A)+norm(B)+norm(c)+R);
        const double step=(instr::abs(w)*norm(cross(n,p-B))+instr::abs(v)*norm(cross(z,c-A)))*(b-a)/N+rounding;
        const auto s=low_samples<N>([&](int i){return distance(p,moments[size_t(i)]);},step,enough);
        double best=s.lowest;
        if(best<enough) return best;
        // refine the lowest local minima
        std::vector<std::pair<double,int>> cand;
        for(int i=0;i<=N;++i) if(s.f[size_t(i)]<=best+step && s.valley(i)) cand.push_back({s.f[size_t(i)],i});
        std::stable_sort(cand.begin(),cand.end());
        for(size_t k=0;k<cand.size() && k<4 && !(cand[k].first>best+step);++k) {
            int i=cand[k].second;
            double l=a+(b-a)*std::max(i-1,0)/N,h=a+(b-a)*std::min(i+1,N)/N;
            for(int it=0;it<60;++it) {
                double p1=l+(h-l)*.381966011250105,p2=h-(h-l)*.381966011250105;
                if(distance(p,at(p1))<distance(p,at(p2))) h=p2; else l=p1;
            }
            best=std::min(best,distance(p,at(.5*(l+h))));
        }
        return best;
    }
};

// A valley: along a curve in (u,t) (d,l) comes close to zero without a zero. That is a fold of (u,t) -> (d,l) whose
// image lies just beside the origin. Across the valley the contact point turns half around the tube over a strip of
// width eps(t) (a smooth bend of radius r), which a grid in (u,t) does not resolve. The patches therefore get
// parameters (w,t) along the valley: the valley lies on the fixed column boundary w = wk (the valley curve is an
// edge). A band of two columns on each side is redistributed: wk moves to the middle c(t) of the valley, the borders
// of the band stay in place, and towards the valley an analytic function stretches the strip to width lambda: G' = a
// ch/(1-a+a ch), ch = cosh(s/lambda), a = eps/(eps+lambda); close by G = eps sinh(s/lambda) (the angle of the contact
// becomes the Gudermannian of s/lambda), further away G' -> 1. The map is analytic inside every column and row of the
// grid and only continuous across their boundaries (a patch needs no more). Outside the rows of the valley the valley
// boundary runs linearly in t to wk at the end positions; the stretch vanishes at the borders of those rows with a
// high power of the height in the row. The column of a singular point lies outside the band.
struct Valley {
    double wk=0,h=0,lam=0,T0=0,T1=0,ta=0,tb=0,c0=0,c1=0,eps2min=0;
    int j0=0,j1=0;                  // rows of the valley
    std::vector<double> bound;      // row boundaries of the grid
    std::vector<V2> series;         // Chebyshev coefficients of c(t) and eps(t)^2 on [T0, T1]
    double x(double t) const {return (2*t-(T0+T1))/(T1-T0);}
    // c(t) and eps(t)^2
    V2 at(double t) const {
        const double x=this->x(t);
        double c1=0,c2=0,e1=0,e2=0;
        for(size_t k=series.size();k-->1;) {
            const double c=2*x*c1-c2+series[k][0],e=2*x*e1-e2+series[k][1];
            c2=c1;c1=c;
            e2=e1;e1=e;
        }
        return {x*c1-c2+series[0][0],x*e1-e2+series[0][1]};
    }
    double middle(double t) const {return at(t)[0];}
    // atanh(sqrt(y) T)/sqrt(y), analytically continued to y <= 0
    static double F(double y,double T) {
        if(y>1e-3) {double r=instr::sqrt(y);return dmath::atanh(r*T)/r;}
        if(y<-1e-3) {double r=instr::sqrt(-y);return dmath::atan(r*T)/r;}
        double s=0,term=T;
        for(int k=0;k<40;++k) {s+=term/(2*k+1);term*=y*T*T;}
        return s;
    }
    static double power(double x) {double y=x*x;y*=y;return y*y;}   // x^8
    double stretch(double s,double b) const {   // G(s) for s >= 0, b = 1 - a
        if(!(b>0)) return s;
        double z=s/(2*lam),r=dmath::exp(-2*z);
        return s-2*lam*b*F(2*b-1,(1-r)/(1+r));
    }
    // u at parameter w in row j (t inside that row)
    double u(double w,double t,int j) const {
        double s=std::remainder(w-wk,2*PI);
        if(!(instr::abs(s)<2*h)) return w;
        double bt,mu=0,eps2=0;
        if(j<j0) bt=c0+(wk-c0)*((T0-t)/(T0-ta));
        else if(j>j1) bt=c1+(wk-c1)*((t-T1)/(tb-T1));
        else {
            const V2 c=at(t);
            bt=c[0];
            eps2=c[1];
            double th=(t-bound[j])/(bound[j+1]-bound[j]);
            mu=1;
            if(j==j1) mu*=1-power(th);
            if(j==j0) mu*=1-power(1-th);
        }
        double D=bt-wk,b=0;
        if(mu>0) {
            double e=instr::sqrt(std::max(eps2,eps2min));
            b=mu*(lam/(e+lam));
        }
        double G=stretch(instr::abs(s),b)/stretch(2*h,b);
        double v=s>=0?D+(2*h-D)*G:D-(D+2*h)*G;
        return w+(v-s);
    }
};

RingTrack read(const Json& tool,const Json& m) {
    if(!is_kind(tool,"torus") || m.size()!=5) refuse("tumble requires a ring and two axes");
    auto ring=read_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) refuse("tumble: invalid axis");
    RingTrack b{m[3][0].v3(),m[4][0].v3(),unit(m[3][1].v3()),unit(m[4][1].v3()),ring.c,{},{},
               ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(norm(cross(ring.axis,b.z))>1e-12 || !(b.a<b.b)) refuse("tumble: first axis not parallel to the ring axis");
    if(!(ring.r>0 && ring.r<ring.R)) refuse("tumble: ring without a hole");
    V3 h=instr::abs(b.z[0])<.9?V3{1,0,0}:V3{0,1,0};
    b.x=unit(h-dot(h,b.z)*b.z);
    b.y=cross(b.z,b.x);
    for(int i=0;i<=b.N;++i) b.moments.push_back(b.at(b.a+(b.b-b.a)*i/b.N));
    return b;
}

// Middle of the valley at t: the minimum of d^2 + l^2 along u (Gauss-Newton, fast because (d,l) is small there). eps =
// |(d,l)| / |d(d,l)/du|: the width of the strip over which the contact turns around the tube.
bool valley_point(const RingTrack& b,double t,double& u,double& eps) {
    for(int it=0;it<100;++it) {
        auto s=b.orientation(u,t);
        auto J=b.jacobi(u,t);
        double k2=J[0]*J[0]+J[2]*J[2];
        if(!(k2>0)) return false;
        double du=(s.d*J[0]+s.l*J[2])/k2;
        if(!(instr::abs(du)<.05)) return false;
        u-=du;
        if(instr::abs(du)<1e-14) {
            s=b.orientation(u,t);
            J=b.jacobi(u,t);
            eps=dmath::hypot(s.d,s.l)/dmath::hypot(J[0],J[2]);
            return std::isfinite(eps);
        }
    }
    return false;
}

// Follow the valley from a deep grid point in both directions of t. The rows in which the strip is narrower than one
// and a half lambda become the rows of the valley; c(t) and eps(t)^2 come as Chebyshev series over those rows.
// j_singular: row of the singular point (or -1); the valley may not enter it.
std::shared_ptr<const Valley> make_valley(const RingTrack& b,double u0,double t0,double lam,
                                    const std::vector<double>& bound,int j_singular,double ustart,int NOW) {
    auto D=std::make_shared<Valley>();
    D->lam=lam;
    D->bound=bound;
    const int nr=int(bound.size())-1;
    auto row=[&](double t){int j=0;while(j+1<nr && t>=bound[j+1]) ++j;return j;};
    double u=u0,eps=0;
    if(!valley_point(b,t0,u,eps)) refuse("tumble: middle of a valley not found");
    const double edge=1.5*lam,h=(b.b-b.a)/800;
    struct P {double t,u;};
    std::vector<P> trace{{t0,u}};
    int jr[2]={row(t0),row(t0)};
    for(int r:{1,-1}) {
        double t=t0,uu=u,prior=u,e=eps;
        int n=0;
        bool narrow=true;   // still inside the narrow strip
        for(;;) {
            if(narrow) jr[r>0]=row(t);
            double end=r>0?bound[jr[1]+1]:bound[jr[0]];
            if(!narrow && (r>0?!(t<end):!(t>end))) break;
            if(++n>8000) refuse("tumble: valley without an end");
            double guess=n>1?2*uu-prior:uu;
            double tn=t+r*h;
            if(!narrow && (r>0?tn>end:tn<end)) tn=end;
            guess=uu+(guess-uu)*(tn-t)/(r*h);
            t=tn;
            double un=guess;
            if(!valley_point(b,t,un,e) || !(instr::abs(un-guess)<(n>1?.25:5.)*h+1e-9)) refuse("tumble: valley cannot be followed along t");
            prior=uu;
            uu=un;
            trace.push_back({t,uu});
            if(e>=edge) narrow=false;
        }
    }
    std::stable_sort(trace.begin(),trace.end(),[](const P& p,const P& q){return p.t<q.t;});
    D->j0=jr[0];
    D->j1=jr[1];
    if(j_singular>=0 && D->j0<=j_singular && j_singular<=D->j1) refuse("tumble: valley in the row of a singular contact point");
    D->T0=bound[D->j0];
    D->T1=bound[D->j1+1];
    constexpr int N=33;
    std::vector<double> fc(N),fe(N);
    double emin=1e300;
    for(int j=0;j<N;++j) {
        double x=dmath::cos(PI*(N-1-j+.5)/N),t=.5*(D->T0+D->T1)+.5*(D->T1-D->T0)*x;
        size_t k=1;
        while(k+1<trace.size() && trace[k].t<t) ++k;
        const auto &p=trace[k-1],&q=trace[k];
        double uu=p.u+(q.u-p.u)*(t-p.t)/(q.t-p.t),e=0;
        if(!valley_point(b,t,uu,e)) refuse("tumble: middle of a valley not found");
        fc[j]=uu;
        fe[j]=e*e;
        emin=std::min(emin,e);
    }
    auto coef=[&](const std::vector<double>& f) {
        std::vector<double> c(N,0);
        for(int k=0;k<N;++k) {
            double s=0;
            for(int j=0;j<N;++j) s+=f[j]*dmath::cos(PI*k*(N-1-j+.5)/N);
            c[k]=(k?2.:1.)*s/N;
        }
        return c;
    };
    const auto cc=coef(fc),ce=coef(fe);
    for(int k=0;k<N;++k) D->series.push_back({cc[size_t(k)],ce[size_t(k)]});
    D->eps2min=.25*emin*emin;
    D->c0=D->middle(D->T0);
    D->c1=D->middle(D->T1);
    D->ta=bound.front();
    D->tb=bound.back();
    D->h=2*PI/NOW;
    // The valley curve becomes the column boundary wk = ustart + k h for which the valley boundary has to shift least;
    // the band (columns k-2 .. k+1) leaves the column of the singular point (column 0) free.
    double best=1e300;
    for(int k=0;k<NOW;++k) {
        if(j_singular>=0 && (k<3 || k>NOW-2)) continue;
        double wk=ustart+k*D->h,m=0;
        for(int i=0;i<=16;++i) {
            double t=D->T0+(D->T1-D->T0)*i/16;
            m=std::max(m,instr::abs(std::remainder(D->middle(t)-wk,2*PI)));
        }
        if(m<best) {best=m;D->wk=wk;}
    }
    if(!(best<1.5*D->h)) refuse("tumble: valley too oblique for a band of columns");
    // c(t) as the value close to wk (same turn)
    double sh=D->wk+std::remainder(D->c0-D->wk,2*PI)-D->c0;
    D->series[0][0]+=sh;
    D->c0+=sh;
    D->c1+=sh;
    if(std::getenv("WKERN_TRIM_TRACE"))
        std::cerr<<"valley: rows "<<D->j0<<" .. "<<D->j1<<", t "<<D->T0<<" .. "<<D->T1<<", middle "<<D->c0<<" .. "<<D->c1
                 <<", eps min "<<emin<<", wk "<<D->wk<<", shift at most "<<best<<"\n";
    return D;
}

// Add the patches of a swept ring to the bounding.
void ring_patches(std::shared_ptr<const RingTrack> T,int part,Bounding& g) {
    const auto& b=*T;
    // Singular contact points: d = l = 0 (the center circle slides along itself; Whitney umbrella of the trace of the
    // center circle). Find them on a grid and solve them exactly with Newton.
    const int NOW=8;
    double fast=instr::abs(b.v)+instr::abs(b.w);
    int nt=std::max(1,int(std::ceil((b.b-b.a)*fast/.5)));
    const double ht=(b.b-b.a)/nt;
    double large=0;
    for(int j=0;j<=16;++j) for(int i=0;i<16;++i) {
        auto s=b.orientation(2*PI*i/16,b.a+(b.b-b.a)*j/16);
        large=std::max(large,dmath::hypot(s.d,s.l));
    }
    struct Sing {double u,t;};
    std::vector<Sing> sing;
    struct Pit {double x,u,t;};
    std::vector<Pit> pits;   // deep minima without a zero: a valley
    {
        constexpr int MU=720,MT=400;
        std::vector<double> m((MU)*(MT+1));
        for(int j=0;j<=MT;++j) for(int i=0;i<MU;++i) {
            auto s=b.orientation(2*PI*i/MU,b.a+(b.b-b.a)*j/MT);
            m[j*MU+i]=dmath::hypot(s.d,s.l);
        }
        for(int j=0;j<=MT;++j) for(int i=0;i<MU;++i) {
            double x=m[j*MU+i];
            if(!(x<.02*large)) continue;
            bool minimum=true;
            for(int dj=-1;dj<=1 && minimum;++dj) for(int di=-1;di<=1;++di) {
                int jj=j+dj,ii=(i+di+MU)%MU;
                if((di||dj) && jj>=0 && jj<=MT && m[jj*MU+ii]<x) {minimum=false;break;}
            }
            if(!minimum) continue;
            double u=2*PI*i/MU,t=b.a+(b.b-b.a)*j/MT;
            bool zero=false;
            for(int it=0;it<50;++it) {
                auto s=b.orientation(u,t);
                if(dmath::hypot(s.d,s.l)<1e-14*large) {zero=true;break;}
                auto J=b.jacobi(u,t);
                double det=J[0]*J[3]-J[1]*J[2];
                if(!(instr::abs(det)>1e-12*large*large)) break;
                double du=(J[3]*s.d-J[1]*s.l)/det,dt=(-J[2]*s.d+J[0]*s.l)/det;
                u-=du;t-=dt;
            }
            if(!zero || !(t>b.a && t<b.b)) {
                // A local minimum without a zero in the motion: the sheets are regular there. If it is deep, it lies
                // in a valley where the sheet bends sharply: patches along the valley go there.
                if(!(x>1e-6*large)) refuse("tumble: almost singular contact of the center circle without a zero");
                if(x<5e-3*large) pits.push_back({x,2*PI*i/MU,b.a+(b.b-b.a)*j/MT});
                continue;
            }
            u=std::remainder(u,2*PI);
            bool known=false;
            for(auto& q:sing) if(instr::abs(std::remainder(q.u-u,2*PI))+instr::abs(q.t-t)<1e-9) known=true;
            if(!known) sing.push_back({u,t});
        }
    }
    if(sing.size()>1) refuse("tumble: more than one singular contact point");
    // Grid in (u, t); a singular point goes in the middle of a cell.
    double ustart=0;
    size_t j_singular=size_t(-1);   // index of the cell around the singular point
    std::vector<double> bound{b.a};
    if(sing.empty()) {
        for(int j=1;j<=nt;++j) bound.push_back(b.a+(b.b-b.a)*j/nt);
        bound.back()=b.b;
    } else {
        const auto q=sing[0];
        ustart=q.u-PI/NOW;
        double t0=q.t-ht/2,t1=q.t+ht/2;
        if(!(t0>b.a+ht/4 && t1<b.b-ht/4)) refuse("tumble: singular contact point at an end position");
        int n0=std::max(1,int(std::ceil((t0-b.a)/ht-1e-9))),n1=std::max(1,int(std::ceil((b.b-t1)/ht-1e-9)));
        for(int j=1;j<=n0;++j) bound.push_back(b.a+(t0-b.a)*j/n0);
        bound.back()=t0;
        j_singular=bound.size()-1;
        bound.push_back(t1);
        for(int j=1;j<=n1;++j) bound.push_back(t1+(b.b-t1)*j/n1);
        bound.back()=b.b;
    }
    // A valley: the patches get parameters along the valley (see Valley).
    std::shared_ptr<const Valley> valley;
    if(!pits.empty()) {
        auto deep=*std::min_element(pits.begin(),pits.end(),[](const Pit& p,const Pit& q){return p.x<q.x;});
        valley=make_valley(b,deep.u,deep.t,2*PI/NOW/16,bound,j_singular==size_t(-1)?-1:int(j_singular),ustart,NOW);
        for(auto& k:pits)
            if(!(k.t>valley->T0 && k.t<valley->T1 && instr::abs(std::remainder(k.u-valley->middle(k.t),2*PI))<.05))
                refuse("tumble: more than one valley of almost singular contact");
    }
    auto Uw=[valley](double w,double t,int j){return valley?valley->u(w,t,j):w;};
    using Normal=std::function<V3(double,double)>;
    auto patch=[&](Field f,V3 outer,std::string name,Field around,Normal nf={},Normal nom={}) {
        constexpr double h=1e-5;
        V3 nn=cross(f(.5+h,.5)-f(.5-h,.5),f(.5,.5+h)-f(.5,.5-h));
        if(!(norm(nn)>0)) refuse("tumble: stationary piece of the envelope");
        Candidate k;
        const bool rotate=dot(nn,outer)<0;
        k.f=rotate?around:f;
        k.outer=rotate?nom:nf;
        k.part=part;
        k.name=name;
        g.patches.push_back(std::move(k));
    };
    for(int side:{1,-1}) for(int i=0;i<NOW;++i) for(size_t j=0;j+1<bound.size();++j) {
        double u0=ustart+2*PI*i/NOW,u1=ustart+2*PI*(i+1)/NOW,t0=bound[j],t1=bound[j+1];
        if(i==0 && j==j_singular) {
            // The cell around the singular point: four patches from the middle to every side, in polar coordinates. At
            // s = 0 the patch is an arc of the tube circle (the blown-up pole), shared with the other sheet.
            const double cu=sing[0].u,ct=sing[0].t;
            const V2 angle[4]={{u0,t0},{u1,t0},{u1,t1},{u0,t1}};
            for(int k=0;k<4;++k) {
                V2 h0=angle[k],h1=angle[(k+1)%4];
                auto point=[T,side,cu,ct,h0,h1](double s,double q) {
                    double wu=h0[0]+q*(h1[0]-h0[0])-cu,wt=h0[1]+q*(h1[1]-h0[1])-ct;
                    auto st=T->inflated(cu,ct,wu,wt,s);
                    return T->tube(st,side,0,ct+s*wt);
                };
                auto nrm=[T,side,cu,ct,h0,h1](double s,double q) {
                    double wu=h0[0]+q*(h1[0]-h0[0])-cu,wt=h0[1]+q*(h1[1]-h0[1])-ct;
                    auto st=T->inflated(cu,ct,wu,wt,s);
                    return T->normal(side,st,ct+s*wt);
                };
                Field f=[point](double s,double q){return point(s,q);};
                Field around=[point](double s,double q){return point(s,1-q);};
                Normal nf=[nrm](double s,double q){return nrm(s,q);};
                Normal nom=[nrm](double s,double q){return nrm(s,1-q);};
                patch(f,nrm(.5,.5),"sheet "+std::to_string(side)+" singular "+std::to_string(k),around,nf,nom);
            }
            continue;
        }
        const int jj=int(j);
        Field f=[T,Uw,side,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->contact(side,Uw(u0+s*(u1-u0),t,jj),t);};
        Field around=[T,Uw,side,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->contact(side,Uw(u1+s*(u0-u1),t,jj),t);};
        Normal nf=[T,Uw,side,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->normal(side,Uw(u0+s*(u1-u0),t,jj),t);};
        Normal nom=[T,Uw,side,u0,u1,t0,t1,jj](double s,double q){double t=t0+q*(t1-t0);return T->normal(side,Uw(u1+s*(u0-u1),t,jj),t);};
        patch(f,T->normal(side,Uw(.5*(u0+u1),.5*(t0+t1),jj),.5*(t0+t1)),
            "sheet "+std::to_string(side)+" u"+std::to_string(i)+" t"+std::to_string(j),around,nf,nom);
    }
    for(int flank:{-1,1}) for(int i=0;i<NOW;++i) {
        double u0=ustart+2*PI*i/NOW,u1=ustart+2*PI*(i+1)/NOW,t=flank>0?b.b:b.a;
        const int jj=flank>0?int(bound.size())-2:0;
        auto cap=[T,Uw,flank,t,jj](double u,double q) {
            auto s=T->orientation(Uw(u,t,jj),t);
            double psi=flank*PI*q;
            const auto h=dmath::sincos(psi);
            return T->tube(s,h.c,h.s,t);
        };
        Field f=[cap,u0,u1](double s,double q){return cap(u0+s*(u1-u0),q);};
        Field around=[cap,u0,u1](double s,double q){return cap(u1+s*(u0-u1),q);};
        double um=.5*(u0+u1);
        auto s=T->orientation(Uw(um,t,jj),t);
        double m=dmath::hypot(s.d,s.l);
        V3 U=(1/m)*(s.l*s.e-s.d*b.z),V=(1/m)*(s.d*s.e+s.l*b.z);
        double psi=flank*PI*.5;
        patch(f,T->direction(on_circle(psi,U,V),t),
            (flank<0?"begin u":"end u")+std::to_string(i),around);
    }
}

double scale(const RingTrack& b) {
    V3 lo{1e300,1e300,1e300},hi=-1*lo;
    for(int j=0;j<=64;++j) for(int i=0;i<32;++i) for(int k=0;k<8;++k) {
        double t=b.a+(b.b-b.a)*j/64;
        auto s=b.orientation(2*PI*i/32,t);
        double psi=2*PI*k/8;
        V3 q=b.world(s.p+b.r*on_circle(psi,s.e,b.z),t);
        for(int a=0;a<3;++a){lo[a]=std::min(lo[a],q[a]);hi[a]=std::max(hi[a],q[a]);}
    }
    return norm(hi-lo);
}
}

bool tumble_local(const Json& tool,const Json& m);

void ring_tumble(Shell& s,const Json& tool,const Json& m) {
    auto T=std::make_shared<const RingTrack>(read(tool,m));
    Bounding g;
    g.scale=scale(*T);
    g.grid_cell=std::min(g.scale/120,T->r/4);
    ring_patches(T,0,g);
    const double S=g.scale;
    g.choose=[T,S](V3 x,int) {
        double d=T->depth(x,-1e-6*S);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    limit(s,g);
}

// workpiece = ["sweep", ring, motion]; operation union, difference or intersection.
void ring_tumble_operation(Shell& s,const Json& o) {
    auto G=o.field("tool"),W=o.field("workpiece"),bw=o.field("motion"),op=o.field("operation");
    if(!W || W->size()!=3 || !op) refuse("operation of two sweeps requires workpiece [sweep, ring, motion]");
    auto TG=std::make_shared<const RingTrack>(read(*G,*bw));
    auto TW=std::make_shared<const RingTrack>(read((*W)[1],(*W)[2]));
    std::string kind=op->s;
    if(kind!="union" && kind!="difference" && kind!="intersection") refuse("unknown operation of two sweeps: "+kind);
    Bounding g;
    g.scale=std::max(scale(*TG),scale(*TW));
    g.grid_cell=std::min(g.scale/120,std::min(TG->r,TW->r)/4);
    // part 0: workpiece, part 1: tool
    ring_patches(TW,0,g);
    ring_patches(TG,1,g);
    if(kind=="difference") g.times[1]=true;
    const double S=g.scale;
    g.choose=[TG,TW,S,kind](V3 x,int part) {
        auto sign=[S](double d){return d>1e-9*S?1:(d<-1e-6*S?-1:0);};
        // first: does x lie on the boundary of its own sweep
        double own=(part?TG:TW)->depth(x,-1e-6*S);
        if(own<-1e-6*S) return -1;
        if(!(own>-1e-9*S)) return 0;
        int other=sign((part?TW:TG)->depth(x,-1e-6*S));
        if(other==0) return 0;
        bool inner=other<0;
        if(kind=="union") return inner?-1:1;
        if(kind=="intersection") return inner?1:-1;
        // difference workpiece - tool
        if(part==0) return inner?-1:1;
        return inner?1:-1;
    };
    // 1-Lipschitz measure, positive where x certainly does not lie on the boundary: inside its own sweep, or on the
    // wrong side of the other. A patch then drops out only if that holds with margin on a dense grid (test points
    // alone miss a small kept piece, such as the end cap of one sweep inside the other for the intersection). depth()
    // is the minimum over a grid in t with refinement: the deduction covers a missed minimum.
    g.margin=[TG,TW,S,kind](V3 x,int part) {
        const double own=(part?TG:TW)->depth(x),other=(part?TW:TG)->depth(x);
        const bool outer_away=kind=="intersection" || (kind=="difference" && part==1);
        return std::max(-own,outer_away?other:-other)-2e-3*S;
    };
    limit(s,g);
}
}
