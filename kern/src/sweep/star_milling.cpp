// Star-shaped union of cutters: a workpiece minus the tracks of a series of cutters in sequence.
//
// A series of sweeps in which each workpiece is the result of the previous sweep equals the first workpiece minus the
// union of all tracks. Look from the center O of the floor of the workpiece. If every cutter, once entered along a ray
// from O, removes the rest of that ray to outside the workpiece (together with the other tracks), then {r <= G(u)}
// remains, with G(u) the minimum over the tracks of the distance at which the ray in direction u enters the track.
// That is checked afterwards on sample rays.
//
// G consists of pieces of spheres (a ball mill at a point or shifted along its axis), tori (the ball of a ball mill
// that rotates about an axis through O; the shank points away from O and so never comes first), and the parts of the
// trace of revolution of an upright cutter that circles the z axis (plane, torus, cylinder), plus the boundary of the
// workpiece. Every piece gives the entry distance along a ray in closed form.
//
// The domain is the half sphere of directions above the floor, mapped stereographically onto the unit disk. On it the
// same approach as for the union of tracks over a plane (sweep/ball_mill_paths.cpp): grid with lower and upper bounds,
// intersection curves per pair with marching squares and exact roots, trimming along the curve, a planar graph. If two
// pieces touch at a point of their common tangent (the line where each touches the target), that is a saddle point
// with value zero: a crossing of four branches, found exactly with Newton.
//
// Bores (flat cutter or drill along an axis through O) are not star-shaped: their footprint on G becomes a hole in the
// graph, with wall, floor and tip as trimmed cylinder, plane and cone. Full turns are divided in two by a cut through
// the pole, so that every face spans less than one revolution.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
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
constexpr double INFINITE=std::numeric_limits<double>::infinity();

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
        if(!std::isfinite(fb)) refuse("star: root outside the domain");
    }
    return b;
}

// Stereographic from the south pole: unit disk <-> directions with u_z >= 0.
inline V3 direction(P2 q) {double s=q[0]*q[0]+q[1]*q[1],k=1/(1+s); return {2*q[0]*k,2*q[1]*k,(1-s)*k};}
inline P2 chart_point(V3 u) {u=unit(u); double k=1/(1+u[2]); return {u[0]*k,u[1]*k};}
inline V3 perpendicular(V3 z) {V3 a=instr::abs(z[2])<.7?V3{0,0,1}:V3{1,0,0}; return unit(cross(z,a));}
inline double angle3(V3 a,V3 b) {return dmath::atan2(norm(cross(a,b)),dot(a,b));}

// A piece of G: entry distance along the ray in direction u.
enum End {BAND0,BAND1,LOWER,SIDE,RADIUS0,RADIUS1,HEIGHT0,HEIGHT1};
struct Piece {
    int kind=0;                        // 0 sphere, 1 torus, 2 plane, 3 cylinder, 4 bore
    V3 c{}; double r=0;                 // sphere
    V3 e{0,0,1}; double dc=0,Rc=0,rt=0; // torus: axis e through O, core center dc·e, core radius Rc, tube radius rt
    bool band=false; V3 r0{},r1{}; double Phi=0;   // band: azimuth in [0, Phi] from r0, positive about e
    int arc=0;                         // torus tube: 0 whole, -1 inner lower, +1 outer lower
    V3 n{}; double d=0,a=0,lo=-INFINITE,hi=INFINITE; // plane p·n = d, radius about e in [lo,hi]; cylinder about e, radius a, height in [lo,hi]
    double rb=0;                        // bore about e, radius rb, floor at lo
    int end[2]{-1,-1};                 // band: spheres at start and end (G1)
    bool circuit=false;                  // part of the trace of revolution of an upright cutter
    std::vector<int> ends;

    void half_face(V3 u,double& ue,double& lv,V3& vh) const {
        ue=dot(u,e);
        V3 v=u-ue*e;
        lv=norm(v);
        vh=lv>1e-300?(1/lv)*v:perpendicular(e);
    }
    double branch(double ue,double lv,double s) const {
        double b=dc*ue+s*Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
        if(!(k>=0)) return NaN;
        double t=b-instr::sqrt(k);
        return t>0?t:NaN;
    }
    double hu(V3 u) const {
        switch(kind) {
        case 0: {double b=dot(c,u),k=r*r-dot(c,c)+b*b; if(!(k>0)) return NaN; double t=b-instr::sqrt(k); return t>0?t:NaN;}
        case 1: {
            double ue,lv; V3 vh;
            half_face(u,ue,lv,vh);
            double t=branch(ue,lv,1);
            if(!band && !arc) {double t2=branch(ue,lv,-1); if(std::isfinite(t2) && !(t<=t2)) t=t2;}
            return t;
        }
        case 2: {double un=dot(u,n); return un>0?d/un:NaN;}
        case 3: {double ue=dot(u,e),lv=instr::sqrt(std::max(0.,1-ue*ue)); return lv>0?a/lv:NaN;}
        }
        return NaN;
    }
    // Gradient of the entry distance to u (as a function of the vector u in the formulas of hu).
    V3 dhu(V3 u) const {
        switch(kind) {
        case 0: {double b=dot(c,u),k=r*r-dot(c,c)+b*b; return (1-b/instr::sqrt(k))*c;}
        case 1: {
            double ue,lv; V3 vh;
            half_face(u,ue,lv,vh);
            double s=1;
            if(!band && !arc) {double t=branch(ue,lv,1),t2=branch(ue,lv,-1); if(std::isfinite(t2) && !(t<=t2)) s=-1;}
            double b=dc*ue+s*Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
            return (1-b/instr::sqrt(k))*(dc*e+(s*Rc)*vh);
        }
        case 2: {double un=dot(u,n); return (-d/(un*un))*n;}
        case 3: {double ue=dot(u,e),l2=std::max(0.,1-ue*ue); return (a*ue/(l2*instr::sqrt(l2)))*e;}
        }
        return {NaN,NaN,NaN};
    }
    double h(P2 q) const {return hu(direction(q));}
    // Gradient of h in the chart plane (chain rule with the derivative of the stereographic chart).
    P2 dh(P2 q) const {
        double s=q[0]*q[0]+q[1]*q[1],k=1/(1+s),k2=k*k;
        V3 g=dhu(direction(q));
        V3 d0{2*k-4*q[0]*q[0]*k2,-4*q[0]*q[1]*k2,-4*q[0]*k2},d1{-4*q[0]*q[1]*k2,2*k-4*q[1]*q[1]*k2,-4*q[1]*k2};
        return {dot(g,d0),dot(g,d1)};
    }
    V3 point(P2 q) const {V3 u=direction(q); return hu(u)*u;}
    double edge(P2 q) const {
        V3 u=direction(q);
        switch(kind) {
        case 0: {double b=dot(c,u); return r*r-dot(c,c)+b*b;}
        case 1: {
            double ue,lv; V3 vh;
            half_face(u,ue,lv,vh);
            double b=dc*ue+Rc*lv,k=rt*rt-dc*dc-Rc*Rc+b*b;
            if(!band && !arc) {double b2=dc*ue-Rc*lv; k=std::max(k,rt*rt-dc*dc-Rc*Rc+b2*b2);}
            return k;
        }
        case 2: return dot(u,n);
        case 3: return 1-instr::abs(dot(u,e));
        }
        return -1;
    }
    double endf(int kindf,P2 q) const {
        V3 u=direction(q);
        switch(kindf) {
        case BAND0: case BAND1: {
            double ue,lv; V3 vh;
            half_face(u,ue,lv,vh);
            return kindf==BAND0?dot(cross(r0,vh),e):dot(cross(vh,r1),e);
        }
        case LOWER: case SIDE: {
            double ue,lv; V3 vh;
            half_face(u,ue,lv,vh);
            double t=branch(ue,lv,1);
            V3 w=t*u-(dc*e+Rc*vh);
            return kindf==LOWER?-dot(w,e):arc*dot(w,vh);
        }
        case RADIUS0: case RADIUS1: {
            V3 X=hu(u)*u;
            double rho=norm(X-dot(X,e)*e);
            return kindf==RADIUS0?rho-lo:hi-rho;
        }
        case HEIGHT0: return dot(hu(u)*u,e)-lo;
        case HEIGHT1: return hi-dot(hu(u)*u,e);
        }
        return 1;
    }
    bool inner(P2 q) const {
        if(kind==4) return false;
        if(!std::isfinite(h(q)) || !(edge(q)>0)) return false;
        for(int f:ends) if(!(endf(f,q)>=0)) return false;
        return true;
    }
    void make_ends() {
        ends.clear();
        if(kind==1 && band) {ends.push_back(BAND0);ends.push_back(BAND1);}
        if(kind==1 && arc) {ends.push_back(LOWER);ends.push_back(SIDE);}
        if(kind==2) {if(std::isfinite(lo)) ends.push_back(RADIUS0); if(std::isfinite(hi)) ends.push_back(RADIUS1);}
        if(kind==3) {if(std::isfinite(lo)) ends.push_back(HEIGHT0); if(std::isfinite(hi)) ends.push_back(HEIGHT1);}
    }
};

// A piece symmetric about the z axis: only such a face can run around the pole.
bool around_z(const Piece& S) {
    auto along_z=[](V3 a){return instr::abs(a[0])<=1e-12 && instr::abs(a[1])<=1e-12;};
    switch(S.kind) {
    case 0: return dmath::hypot(S.c[0],S.c[1])<=1e-12*norm(S.c);
    case 1: return !S.band && !S.arc && along_z(S.e);
    case 2: return along_z(S.n);
    case 3: case 4: return along_z(S.e);
    }
    return false;
}

double drill_mill3(const Piece& Z,V3 X) {double ax=dot(X,Z.e); V3 p=X-ax*Z.e; return dot(p,p)-Z.rb*Z.rb;}
double drill_mill(const Piece& A,const Piece& Z,P2 q) {return drill_mill3(Z,A.point(q));}

// Cap of directions a piece can hit: center and angular radius.
void cap(const Piece& S,V3& m,double& w) {
    switch(S.kind) {
    case 0: m=unit(S.c); w=dmath::asin(std::min(1.,S.r/norm(S.c))); return;
    case 1: {
        double dist=dmath::hypot(S.dc,S.Rc),sil=dmath::asin(std::min(1.,S.rt/dist));
        if(!S.band) {m=S.e; w=std::min(PI,PI/2-dmath::atan2(S.dc,S.Rc)+sil); return;}
        V3 rm=roll(S.r0,S.e,S.Phi/2);
        V3 C0=S.dc*S.e+S.Rc*S.r0,Cm=S.dc*S.e+S.Rc*rm;
        m=unit(Cm);
        w=angle3(C0,Cm)+sil;
        return;
    }
    case 4: m=S.e; w=1.02*dmath::atan2(S.rb,S.lo); return;
    default: m={0,0,1}; w=PI; return;
    }
}

// Lower and upper bound of the entry distance over a cap (center uc, angular radius w). False: the piece does not
// occur in the cap. Upper bound infinite if the piece does not cover the whole cap.
bool sphere_bound(double dist,double rr,double bmin,double bmax,double& lo,double& up) {
    double sil=dmath::asin(std::min(1.,rr/dist));
    if(bmin>=sil) return false;
    double s=dmath::sin(bmin);
    lo=dist*dmath::cos(bmin)-instr::sqrt(std::max(0.,rr*rr-dist*dist*s*s));
    if(bmax<sil) {s=dmath::sin(bmax); up=dist*dmath::cos(bmax)-instr::sqrt(std::max(0.,rr*rr-dist*dist*s*s));}
    else up=INFINITE;
    return true;
}
bool bounds(const Piece& S,V3 uc,double w,double& lower,double& upper) {
    upper=INFINITE;
    lower=-INFINITE;
    switch(S.kind) {
    case 0: {
        double b=angle3(uc,S.c);
        return sphere_bound(norm(S.c),S.r,std::max(0.,b-w),b+w,lower,upper);
    }
    case 1: {
        double dist=dmath::hypot(S.dc,S.Rc),thC=dmath::atan2(S.dc,S.Rc);
        double del=dmath::asin(std::clamp(dot(uc,S.e),-1.,1.));
        double D=instr::abs(del-thC),lo1=0,up1=INFINITE;
        bool on=sphere_bound(dist,S.rt,std::max(0.,D-w),D+w,lo1,up1);
        if(!S.band && !S.arc) {
            double D2=instr::abs(PI-thC-del),lo2,up2;
            if(sphere_bound(dist,S.rt,std::max(0.,D2-w),D2+w,lo2,up2)) {
                if(!on) {lo1=lo2;up1=up2;on=true;}
                else {lo1=std::min(lo1,lo2);up1=std::min(up1,up2);}
            }
        }
        if(!on) return false;
        lower=lo1;
        bool covers=S.arc==0;
        if(S.band) {
            V3 v=uc-dot(uc,S.e)*S.e;
            double lv=norm(v),spread=PI,phi=0;
            if(lv>1e-12 && instr::abs(del)+w<PI/2-1e-9)
                spread=1.02*dmath::asin(std::min(1.,dmath::sin(w)/dmath::cos(instr::abs(del)+w)));
            if(lv>1e-12) {
                V3 vh=(1/lv)*v;
                phi=dmath::atan2(dot(cross(S.r0,vh),S.e),dot(S.r0,vh));
                if(phi<0) phi+=2*PI;
            }
            double dst=phi<=S.Phi?0:std::min(phi-S.Phi,2*PI-phi);
            if(spread<PI && dst>spread) return false;
            covers=covers && spread<PI && phi-spread>=0 && phi+spread<=S.Phi;
        }
        if(covers) upper=up1;
        return true;
    }
    case 2: {
        double g=angle3(uc,S.n),gmin=std::max(0.,g-w);
        if(gmin>=PI/2) return false;
        // A plane perpendicular to its axis with a bounded radius [lo, hi] (and d > 0): only heights el = 90° - g with
        // d·cot(el) in [lo, hi] occur.
        if(!S.ends.empty() && norm(cross(S.n,S.e))<=1e-12 && S.d>0) {
            double e0=PI/2-g-w,e1=PI/2-g+w;
            if(std::isfinite(S.hi)) e0=std::max(e0,dmath::atan2(S.d,S.hi));
            if(std::isfinite(S.lo) && S.lo>0) e1=std::min(e1,dmath::atan2(S.d,S.lo));
            if(e0>e1 || e1<=0) return false;
            gmin=std::max(0.,PI/2-e1);
        }
        lower=S.d/dmath::cos(gmin);
        if(S.ends.empty() && g+w<PI/2) upper=S.d/dmath::cos(g+w);
        return true;
    }
    case 3: {
        // Height along the axis on the cylinder: a·tan(el); bounded heights [lo, hi] limit el.
        double els=dmath::asin(std::clamp(dot(uc,S.e),-1.,1.)),el=instr::abs(els);
        double e0=els-w,e1=els+w;
        if(std::isfinite(S.lo)) e0=std::max(e0,dmath::atan2(S.lo,S.a));
        if(std::isfinite(S.hi)) e1=std::min(e1,dmath::atan2(S.hi,S.a));
        if(e0>e1) return false;
        double emin=e0<=0 && e1>=0?0.:std::min(instr::abs(e0),instr::abs(e1));
        if(emin>=PI/2) return false;
        lower=S.a/dmath::cos(emin);
        if(S.ends.empty() && el+w<PI/2) upper=S.a/dmath::cos(el+w);
        return true;
    }
    case 4: return angle3(uc,S.e)-w<=1.02*dmath::atan2(S.rb,S.lo)+1e-9;
    }
    return false;
}

using Clock_=std::chrono::steady_clock;
double since(Clock_::time_point t){return std::chrono::duration<double>(Clock_::now()-t).count();}

struct Event {double s; int kind,who,which;}; // kind: 0 boundary of the domain, 1 silhouette, 2 end, 3 intersection, 4 crossing, 5 cut

struct Arc {
    int kind=0;              // 0 intersection curve, 1 G1 circle, 2 boundary of the domain, 3 rim of a bore, 4 cut
    int P=-1,Q=-1;
    int left=-1,right=-1;
    std::vector<P2> p;
    int end=0;
    bool xa=false,xb=false;   // starts or ends at a crossing
    int va=-1,vb=-1;
};

struct Node {P2 p{}; V3 X{}; int n=0;};

// A track for the coverage check: what the cutter removes in that motion.
struct Track {
    int kind=0;              // 0 ball rotates about k through O, 1 ball shifts along its axis, 2 circuit about z, 3 bore
    V3 k{},a0{},a{};
    double Phi=0; bool full=false;
    double cd=0,r=0,top=0,cin=0;
    double R=0,z=0,rc=0,L=0;
    double tip=0,tank=0;      // bore: tip along the axis, tangent of the half apex angle (0: flat)
    bool contains(V3 p) const {
        const double m=1e-9;
        auto capsule=[&](V3 axis,double c0) {
            double ax=dot(p,axis);
            double perp=norm(p-ax*axis);
            if(ax>=c0-m && ax<=top+m && perp<=r+m) return true;
            return norm(p-c0*axis)<=r+m;
        };
        switch(kind) {
        case 0: {
            V3 ap=a0-dot(a0,k)*k,pp=p-dot(p,k)*k;
            double t=dmath::atan2(dot(cross(ap,pp),k),dot(ap,pp));
            if(!full) {
                double lo=std::min(0.,Phi),hi=std::max(0.,Phi);
                double best_val=t;
                for(double s2:{t-2*PI,t,t+2*PI}) if(s2>=lo && s2<=hi) best_val=s2;
                if(best_val<lo || best_val>hi) best_val=instr::abs(t-lo)<instr::abs(t-hi)?lo:hi;
                t=std::clamp(best_val,lo,hi);
                if(capsule(roll(a0,k,lo),cd) || capsule(roll(a0,k,hi),cd)) return true;
            }
            return capsule(roll(a0,k,t),cd);
        }
        case 1: return capsule(a,cin);
        case 2: {
            double rho=dmath::hypot(p[0],p[1]),hh=p[2]-z;
            if(hh<-m || hh>L+m) return false;
            double t=std::max(0.,hh),pr=t<rc?r-rc+instr::sqrt(std::max(0.,rc*rc-(rc-t)*(rc-t))):r;
            return instr::abs(rho-R)<=pr+m;
        }
        case 3: {
            double ax=dot(p,a);
            if(ax<tip-m || ax>top+m) return false;
            double perp=norm(p-ax*a),rr=tank>0?std::min(r,(ax-tip)*tank):r;
            return perp<=rr+m;
        }
        }
        return false;
    }
};

struct Star {
    std::vector<Piece> st;
    double hK=0;
    int nn=0;                 // cells per axis
    double g0=0,g0y=0;    // origin of the grid in x and y (different: no grid line along a diagonal)
    std::vector<V3> cm;       // cap center per cell
    std::vector<double> cw;   // cap angle per cell
    std::vector<std::vector<int>> over;
    std::vector<Arc> arcs;
    std::vector<P2> crossp;    // crossings found
    double eps=1e-12,epsf=1e-12,scale=1;
    P2 tc{1,0},nc{0,1};
    bool check=false;
    // Only for the check output (WKERN_SWEEP_CHECK).
    double time_cross=0,time_mars=0,time_prune=0;
    size_t count_cells=0,count_swap=0;
    std::map<std::string,std::pair<size_t,size_t>> pair_count;

    int grid_cell(P2 q) const {
        int i=int(std::floor((q[0]-g0)/hK)),j=int(std::floor((q[1]-g0y)/hK));
        if(i<0 || j<0 || i>=nn || j>=nn) return -1;
        return j*nn+i;
    }
    void candidates(P2 a,P2 b,std::vector<int>& k) const {
        k.clear();
        double m=1e-9;
        int i0=int(std::floor((std::min(a[0],b[0])-m-g0)/hK)),i1=int(std::floor((std::max(a[0],b[0])+m-g0)/hK));
        int j0=int(std::floor((std::min(a[1],b[1])-m-g0y)/hK)),j1=int(std::floor((std::max(a[1],b[1])+m-g0y)/hK));
        for(int j=std::max(0,j0);j<=std::min(nn-1,j1);++j) for(int i=std::max(0,i0);i<=std::min(nn-1,i1);++i)
            for(int s:over[size_t(j*nn+i)]) k.push_back(s);
        std::stable_sort(k.begin(),k.end());
        k.erase(std::unique(k.begin(),k.end()),k.end());
    }
    bool g1(int a,int b) const {
        auto& A=st[size_t(a)];
        auto& B=st[size_t(b)];
        return (A.kind==1 && (A.end[0]==b || A.end[1]==b)) || (B.kind==1 && (B.end[0]==a || B.end[1]==a));
    }
    bool at_cross(P2 q) const {for(auto& x:crossp) if(length(x-q)<1e-9) return true; return false;}
    // Lowest piece at q; if a bore lies inside it: that bore.
    int minimum(P2 q,const std::vector<int>& k,double& z) const {
        int best=-1;
        z=INFINITE;
        for(int s:k) if(st[size_t(s)].inner(q)) {
            double hv=st[size_t(s)].h(q);
            if(hv<z) {z=hv;best=s;}
        }
        if(best<0) return best;
        for(int s:k) if(st[size_t(s)].kind==4 && drill_mill(st[size_t(best)],st[size_t(s)],q)<0) return s;
        return best;
    }
    void cap_cell(V3 m,double w,int& i0,int& i1,int& j0,int& j1) const;
    void grid();
    void traces();
    void trace(int P,int Q,const std::vector<int>& cells);
    void prune(int P,int Q,const std::vector<P2>& chain,bool closed,bool xa,bool xb);
    void circles();
};

void Star::cap_cell(V3 m,double w,int& i0,int& i1,int& j0,int& j1) const {
    i0=0;j0=0;i1=nn-1;j1=nn-1;
    if(w>=PI/2+.4 || angle3(m,{0,0,-1})<=w+.2) return;
    V3 x=perpendicular(m),y=cross(m,x);
    double lo[2]={1e300,1e300},hi[2]={-1e300,-1e300};
    const int N=96;
    for(int i=0;i<=N;++i) {
        double t=2*PI*i/N;
        V3 u=on_circle(w,m,on_circle(t,x,y));
        P2 q=chart_point(u);
        for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],q[k]);hi[k]=std::max(hi[k],q[k]);}
    }
    P2 qm=chart_point(m);
    for(int k=0;k<2;++k) {lo[k]=std::min(lo[k],qm[k]);hi[k]=std::max(hi[k],qm[k]);}
    double margin=.002*(hi[0]-lo[0]+hi[1]-lo[1])+hK;
    i0=std::max(0,int(std::floor((lo[0]-margin-g0)/hK)));i1=std::min(nn-1,int(std::floor((hi[0]+margin-g0)/hK)));
    j0=std::max(0,int(std::floor((lo[1]-margin-g0y)/hK)));j1=std::min(nn-1,int(std::floor((hi[1]+margin-g0y)/hK)));
}

// ------------------------------------------------------------------ grid and prefilter
void Star::grid() {
    g0=-1-2.2371*hK;
    g0y=-1-2.6180*hK;
    nn=int(std::ceil((2+6*hK)/hK));
    const size_t N=size_t(nn)*size_t(nn);
    cm.resize(N);cw.resize(N);
    for(int j=0;j<nn;++j) for(int i=0;i<nn;++i) {
        P2 m{g0+(i+.5)*hK,g0y+(j+.5)*hK};
        V3 u=direction(m);
        double w=0;
        for(int k=0;k<4;++k) w=std::max(w,angle3(u,direction({g0+(i+(k&1))*hK,g0y+(j+(k>>1))*hK})));
        cm[size_t(j*nn+i)]=u;cw[size_t(j*nn+i)]=1.02*w+1e-12;
    }
    std::vector<std::vector<std::pair<int,double>>> present(N);
    std::vector<double> upper(N,INFINITE);
    for(size_t s=0;s<st.size();++s) {
        V3 m; double w;
        cap(st[s],m,w);
        int i0,i1,j0,j1;
        cap_cell(m,w,i0,i1,j0,j1);
        for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
            size_t k=size_t(j*nn+i);
            double lo,up;
            if(!bounds(st[s],cm[k],cw[k],lo,up)) continue;
            present[k].push_back({int(s),lo});
            upper[k]=std::min(upper[k],up);
        }
    }
    over.assign(N,{});
    const double tol=1e-9*scale;
    for(size_t k=0;k<N;++k) for(auto& [s,lo]:present[k])
        if(st[size_t(s)].kind==4 || lo<=upper[k]+tol) over[k].push_back(s);
}

// ------------------------------------------------------------------ intersection curves
void Star::traces() {
    // Pairs per cell. In a cell with more than two candidates the bounds are determined again on 4 x 4 subcells: a
    // point of the intersection curve P = Q on the envelope lies in a subcell where P and Q both stay below the upper
    // bound. That drops pairs that intersect only below a third piece.
    std::map<std::pair<int,int>,std::vector<int>> pairs;
    const double tol=1e-9*scale;
    const int D=4;
    std::vector<std::pair<int,int>> cell_pairs;
    std::vector<int> lev;
    std::vector<double> lo,up;
    std::vector<char> on;
    auto append=[&](const std::vector<int>& o) {
        for(size_t a=0;a<o.size();++a) for(size_t b=a+1;b<o.size();++b) {
            int x=o[a],y=o[b];
            bool bx=st[size_t(x)].kind==4,by=st[size_t(y)].kind==4;
            if(bx && by) continue;
            if(g1(x,y)) continue;
            if(bx) std::swap(x,y);
            cell_pairs.push_back({x,y});
        }
    };
    for(size_t k=0;k<over.size();++k) {
        auto& o=over[k];
        if(o.size()<2) continue;
        cell_pairs.clear();
        if(o.size()==2) append(o);
        else {
            const int i=int(k)%nn,j=int(k)/nn;
            const double hs=hK/D;
            lo.resize(o.size());up.resize(o.size());on.resize(o.size());
            for(int sj=0;sj<D;++sj) for(int si=0;si<D;++si) {
                const double x0=g0+i*hK+si*hs,y0=g0y+j*hK+sj*hs;
                V3 u=direction({x0+.5*hs,y0+.5*hs});
                double w=0;
                for(int c=0;c<4;++c) w=std::max(w,angle3(u,direction({x0+(c&1)*hs,y0+(c>>1)*hs})));
                w=1.02*w+1e-12;
                double upper=INFINITE;
                for(size_t a=0;a<o.size();++a) {
                    on[a]=bounds(st[size_t(o[a])],u,w,lo[a],up[a]);
                    if(on[a]) upper=std::min(upper,up[a]);
                }
                lev.clear();
                for(size_t a=0;a<o.size();++a)
                    if(on[a] && (st[size_t(o[a])].kind==4 || lo[a]<=upper+tol)) lev.push_back(o[a]);
                append(lev);
            }
            std::stable_sort(cell_pairs.begin(),cell_pairs.end());
            cell_pairs.erase(std::unique(cell_pairs.begin(),cell_pairs.end()),cell_pairs.end());
        }
        for(auto& pq:cell_pairs) pairs[pq].push_back(int(k));
    }
    if(check) std::fprintf(stderr,"star: %zu pieces, %d x %d cells, %zu pairs\n",st.size(),nn,nn,pairs.size());
    for(auto& [pq,cells]:pairs) trace(pq.first,pq.second,cells);
    if(check) std::fprintf(stderr,"star: crossings %.2f s, marching squares %.2f s (%zu cells, %zu with sign change), trimming %.2f s\n",
                           time_cross,time_mars,count_cells,count_swap,time_prune);
    if(check) for(auto& [k,v]:pair_count) std::fprintf(stderr,"star: pairs %s: %zu pairs, %zu cells\n",k.c_str(),v.first,v.second);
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
    if(f0==0) {out=c;return true;}
    if(std::isfinite(fa) && (fa<0)!=(f0<0)) out=c+root(g,-w,0.,fa,f0)*n;
    else if(std::isfinite(fb) && (fb<0)!=(f0<0)) out=c+root(g,0.,w,f0,fb)*n;
    else return false;
    return true;
}

void Star::trace(int P,int Q,const std::vector<int>& cells) {
    const Piece& A=st[size_t(P)];
    const Piece& B=st[size_t(Q)];
    const bool bz=B.kind==4;
    auto F=[&](P2 q){return bz?drill_mill(A,B,q):A.h(q)-B.h(q);};
    std::vector<int> in;
    for(int k:cells) {
        int i=k%nn,j=k/nn;
        for(int b=-1;b<=1;++b) for(int a=-1;a<=1;++a) {
            int x=i+a,y=j+b;
            if(x>=0 && y>=0 && x<nn && y<nn) in.push_back(y*nn+x);
        }
    }
    std::stable_sort(in.begin(),in.end());
    in.erase(std::unique(in.begin(),in.end()),in.end());
    if(check) {
        char sl[64];
        std::snprintf(sl,sizeof sl,"%d%s%s-%d%s%s",A.kind,A.band?"b":"",A.circuit?"o":"",B.kind,B.band?"b":"",B.circuit?"o":"");
        auto& pt=pair_count[sl];
        pt.first+=1;pt.second+=in.size();
    }
    // Crossings: saddle points of F with value zero.
    auto tk=Clock_::now();
    std::vector<P2> xs;
    if(!bz) {
        const double tolX=1e-10*scale;
        auto derivatives=[&](P2 m,double dd,double& f0,double& gx,double& gy,double& hxx,double& hyy,double& hxy) {
            f0=F(m);
            double a1=F(m+P2{dd,0}),a0=F(m-P2{dd,0}),b1=F(m+P2{0,dd}),b0=F(m-P2{0,dd});
            double c11=F(m+P2{dd,dd}),c01=F(m+P2{-dd,dd}),c10=F(m+P2{dd,-dd}),c00=F(m+P2{-dd,-dd});
            gx=(a1-a0)/(2*dd);gy=(b1-b0)/(2*dd);
            hxx=(a1-2*f0+a0)/(dd*dd);hyy=(b1-2*f0+b0)/(dd*dd);hxy=(c11-c01-c10+c00)/(4*dd*dd);
            return std::isfinite(f0+a1+a0+b1+b0+c11+c01+c10+c00);
        };
        for(int k:in) {
            int i=k%nn,j=k/nn;
            P2 m{g0+(i+.5)*hK,g0y+(j+.5)*hK};
            double f0,gx,gy,hxx,hyy,hxy;
            if(!derivatives(m,.25*hK,f0,gx,gy,hxx,hyy,hxy)) continue;
            double det=hxx*hyy-hxy*hxy;
            if(!(det<0)) continue;
            P2 x{m[0]-(hyy*gx-hxy*gy)/det,m[1]-(-hxy*gx+hxx*gy)/det};
            if(instr::abs(x[0]-m[0])>.75*hK || instr::abs(x[1]-m[1])>.75*hK) continue;
            // Newton on the exact gradient of F (Hessian with central differences of that gradient): the crossing is
            // then fixed to rounding accuracy, so that the branches leave it smoothly.
            auto G=[&](P2 q){P2 ga=A.dh(q),gb=B.dh(q); return P2{ga[0]-gb[0],ga[1]-gb[1]};};
            bool ok=false;
            double smallest=INFINITE;
            for(int it=0;it<40;++it) {
                P2 g=G(x);
                const double e=1e-6*hK;
                P2 gx1=G(x+P2{e,0}),gx0=G(x-P2{e,0}),gy1=G(x+P2{0,e}),gy0=G(x-P2{0,e});
                if(!std::isfinite(g[0]+g[1]+gx1[0]+gx0[0]+gy1[0]+gy0[0]+gx1[1]+gx0[1]+gy1[1]+gy0[1])) break;
                double a=(gx1[0]-gx0[0])/(2*e),b=(gy1[0]-gy0[0])/(2*e),c=(gx1[1]-gx0[1])/(2*e),d=(gy1[1]-gy0[1])/(2*e);
                double dt=a*d-b*c;
                if(!(instr::abs(dt)>0)) break;
                P2 step{(d*g[0]-b*g[1])/dt,(-c*g[0]+a*g[1])/dt};
                x=x-step;
                smallest=std::min(smallest,length(step));
                if(length(step)<1e-14) {ok=true;break;}
                if(length(x-m)>hK) break;
            }
            if(!ok && !(smallest<1e-12)) continue;
            const double edge_=1e-9;
            if(x[0]<g0+i*hK-edge_ || x[0]>=g0+(i+1)*hK+edge_ || x[1]<g0y+j*hK-edge_ || x[1]>=g0y+(j+1)*hK+edge_) continue;
            if(!(instr::abs(F(x))<=tolX)) continue;
            // On a cell bound the same crossing can be found from two cells.
            bool is_double=false;
            for(auto& y:xs) if(length(y-x)<1e-8) is_double=true;
            if(is_double) continue;
            xs.push_back(x);
            crossp.push_back(x);
        }
    }
    time_cross+=since(tk);
    auto tm=Clock_::now();
    const int ns=6;
    const double h=hK/ns;
    const long long NX=(long long)nn*ns+1;
    // F at a node of the subgrid; deterministic, so shared nodes of two cells are equal.
    auto node=[&](long long I,long long J) {return F({g0+double(I)*h,g0y+double(J)*h});};
    std::unordered_map<long long,int> edge_point;
    std::vector<P2> points;
    std::vector<char> is_cross;
    auto intersection_point=[&](long long I,long long J,int direction_)->int {
        long long key=(J*NX+I)*2+direction_;
        auto it=edge_point.find(key);
        if(it!=edge_point.end()) return it->second;
        P2 a{g0+double(I)*h,g0y+double(J)*h},b=a;
        b[size_t(direction_)]+=h;
        double fa=node(I,J),fb=direction_?node(I,J+1):node(I+1,J);
        double t=root([&](double t){return F(a+t*(b-a));},0.,1.,fa,fb);
        points.push_back(a+t*(b-a));
        is_cross.push_back(0);
        int id=int(points.size())-1;
        edge_point.emplace(key,id);
        return id;
    };
    std::vector<std::array<int,2>> lines;
    // Blocks of 3 x 3 subcells around every crossing.
    std::unordered_map<long long,int> block;
    for(size_t x=0;x<xs.size();++x) {
        long long I=(long long)std::floor((xs[x][0]-g0)/h),J=(long long)std::floor((xs[x][1]-g0y)/h);
        for(long long b=-1;b<=1;++b) for(long long a=-1;a<=1;++a) {
            long long key=(J+b)*NX+(I+a);
            if(block.count(key)) refuse("star: two crossings too close together");
            block[key]=int(x);
        }
        points.push_back(xs[x]);
        is_cross.push_back(1);
        int xid=int(points.size())-1;
        int tally=0;
        auto rib=[&](long long I0,long long J0,int r) {
            double fa=node(I0,J0),fb=r?node(I0,J0+1):node(I0+1,J0);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa>=0)==(fb>=0)) return;
            lines.push_back({xid,intersection_point(I0,J0,r)});
            ++tally;
        };
        for(long long t=-1;t<=1;++t) {
            rib(I+t,J-1,0);
            rib(I+t,J+2,0);
            rib(I-1,J+t,1);
            rib(I+2,J+t,1);
        }
        if(tally!=4) refuse("star: crossing of intersection curves cannot be solved");
    }
    double v[ns+1][ns+1];
    for(int k:in) {
        long long ci=k%nn,cj=k/nn;
        bool pos=false,neg=false;
        for(int b=0;b<=ns;++b) for(int a=0;a<=ns;++a) {
            double f=node(ci*ns+a,cj*ns+b);
            v[b][a]=f;
            if(f>=0) pos=true;
            else if(f<0) neg=true;
        }
        ++count_cells;
        if(!(pos && neg)) continue;
        ++count_swap;
        for(long long J=cj*ns;J<cj*ns+ns;++J) for(long long I=ci*ns;I<ci*ns+ns;++I) {
            if(!block.empty() && block.count(J*NX+I)) continue;
            const long long a_=I-ci*ns,b_=J-cj*ns;
            double f[4]={v[b_][a_],v[b_][a_+1],v[b_+1][a_+1],v[b_+1][a_]};
            if(!std::isfinite(f[0]+f[1]+f[2]+f[3])) continue;
            bool s[4];
            for(int q=0;q<4;++q) s[q]=f[q]>=0;
            auto edge_id=[&](int e) {
                switch(e) {
                case 0: return intersection_point(I,J,0);
                case 1: return intersection_point(I+1,J,1);
                case 2: return intersection_point(I,J+1,0);
                default: return intersection_point(I,J,1);
                }
            };
            bool swap_ends[4];
            int n=0;
            for(int e=0;e<4;++e) {swap_ends[e]=s[e]!=s[(e+1)%4]; if(swap_ends[e]) ++n;}
            if(n==0) continue;
            if(n==2) {
                int rib[2],m=0;
                for(int e=0;e<4;++e) if(swap_ends[e]) rib[m++]=edge_id(e);
                lines.push_back({rib[0],rib[1]});
            } else {
                double fc=F({g0+(double(I)+.5)*h,g0y+(double(J)+.5)*h});
                if(!std::isfinite(fc)) continue;
                if((fc>=0)==s[0]) {lines.push_back({edge_id(0),edge_id(1)});lines.push_back({edge_id(2),edge_id(3)});}
                else {lines.push_back({edge_id(3),edge_id(0)});lines.push_back({edge_id(1),edge_id(2)});}
            }
        }
    }
    time_mars+=since(tm);
    if(lines.empty()) return;
    auto ts=Clock_::now();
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
            if(neighbors[size_t(p)].size()!=2) break;
            int n=-1;
            for(int m:neighbors[size_t(p)]) if(!used[size_t(m)]) n=m;
            l=n;
        }
    };
    for(int rounded=0;rounded<2;++rounded) for(size_t p=0;p<points.size();++p) {
        if(rounded==0 && neighbors[p].size()==2) continue;
        for(int l:neighbors[p]) if(!used[size_t(l)]) {
            std::vector<int> row{int(p)};
            follow(int(p),l,row);
            bool closed=rounded==1 && row.size()>3 && row.front()==row.back();
            std::vector<P2> chain;
            for(int i:row) chain.push_back(points[size_t(i)]);
            if(closed) chain.pop_back();
            if(chain.size()>=2) prune(P,Q,chain,closed,!closed && is_cross[size_t(row.front())],
                                      !closed && is_cross[size_t(row.back())]);
        }
    }
    time_prune+=since(ts);
}

// Trim a chain of P = Q (or of P on the rim of bore Q) to the parts on the envelope.
void Star::prune(int P,int Q,const std::vector<P2>& chain,bool closed,bool xa,bool xb) {
    const Piece& A=st[size_t(P)];
    const Piece& B=st[size_t(Q)];
    const bool bz=B.kind==4;
    auto F=[&](P2 q){return bz?drill_mill(A,B,q):A.h(q)-B.h(q);};
    std::vector<int> k;
    auto valid=[&](P2 q) {
        if(in2(q,q)>1 || !A.inner(q) || (!bz && !B.inner(q))) return false;
        double z=A.h(q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            if(S.kind==4) {if(drill_mill(A,S,q)<-epsf) return false;}
            else if(S.inner(q) && S.h(q)<z-eps) return false;
        }
        return true;
    };
    struct Step {P2 p; int status; Event g;};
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
        const bool va=xa && i==0,vb=xb && i+1==m;
        auto gamma=[&](double s)->P2 {
            if(s<=0) return a;
            if(s>=1) return b;
            double w=.5*l;
            if(va) w=std::min(w,.6*s*l);
            if(vb) w=std::min(w,.6*(1-s)*l);
            P2 u;
            if(!project(F,a+s*d,nrm,w,u)) {
                // Close to a crossing the branches are straight lines and F is no larger than its noise.
                if(((va || vb) && w<1e-7) || l<1e-10) return a+s*d;
                if(check) {
                    V3 ua=direction(a),ub=direction(b);
                    std::fprintf(stderr,"star: follow P %d (kind %d) Q %d (kind %d) s %.6g w %.3g va %d vb %d n %zu i %zu "
                                 "a (%.6f, %.6f, %.6f) b (%.6f, %.6f, %.6f) F(a) %.3g F(b) %.3g F(m) %.3g\n",P,A.kind,Q,B.kind,s,w,
                                 int(va),int(vb),n,i,ua[0],ua[1],ua[2],ub[0],ub[1],ub[2],F(a),F(b),F(a+s*d));
                }
                refuse("star: intersection curve cannot be followed");
            }
            return u;
        };
        std::vector<Event> g;
        auto look=[&](auto f,int kind,int who,int which) {
            double fa=f(a),fb=f(b);
            if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
            double s=root([&](double s){double v=f(gamma(s)); return std::isfinite(v)?v:(fa<0?1.:-1.);},0.,1.,fa,fb);
            g.push_back({s,kind,who,which});
        };
        look([&](P2 q){return 1-in2(q,q);},0,-1,0);
        look([&](P2 q){return in2(q,nc);},5,-1,0);
        auto domain=[&](int s) {
            auto& S=st[size_t(s)];
            look([&](P2 q){return S.edge(q);},1,s,0);
            for(int f:S.ends) look([&](P2 q){return S.endf(f,q);},2,s,f);
        };
        domain(P);
        if(!bz) domain(Q);
        for(int s:k) if(s!=P && s!=Q) {
            auto& S=st[size_t(s)];
            if(S.kind==4) {look([&](P2 q){return drill_mill(A,S,q);},3,s,0);continue;}
            look([&](P2 q){return S.h(q)-A.h(q);},3,s,0);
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
    std::vector<Step> row;
    for(size_t i=0;i<m;++i) {
        row.push_back({chain[i],status[i][0],{0,i==0 && xa?4:-1,-1,0}});
        for(size_t j=0;j<happens[i].size();++j)
            row.push_back({happens[i][j].second,status[i][j+1],happens[i][j].first});
    }
    for(size_t i=0;i<row.size();++i) if(row[i].status<0) row[i].status=i?row[i-1].status:0;
    if(!closed) row.push_back({chain.back(),0,{0,xb?4:-1,-1,0}});
    const size_t R=row.size();
    auto created=[&](std::vector<P2> pts,const Event& ga,const Event& gb) {
        if(A.circuit || B.circuit) refuse("star: edge between two parts of a trace of revolution in the envelope (G1 edges of a circuit are missing)");
        if(pts.size()<2) return;
        double long_len=0;
        for(size_t i=0;i+1<pts.size();++i) long_len+=length(pts[i+1]-pts[i]);
        if(long_len<1e-7) return;
        bool xs[2]={ga.kind==4,gb.kind==4};
        const Event* ge[2]={&ga,&gb};
        for(int z=0;z<2;++z) {
            auto& e=*ge[z];
            P2 q=z?pts.back():pts.front();
            if(e.kind==1 || e.kind==2) {
                bool ok=false;
                if(at_cross(q)) {ok=true;xs[z]=true;}
                else if(e.kind==2 && e.who>=0) {
                    auto& S=st[size_t(e.who)];
                    if(S.kind==1 && S.band && (e.which==BAND0 || e.which==BAND1) && S.end[e.which==BAND0?0:1]>=0) ok=true;
                }
                if(!ok) {
                    if(check) {
                        auto& W=st[size_t(e.who>=0?e.who:P)];
                        V3 u=direction(q);
                        std::fprintf(stderr,"star: wall P %d (kind %d) Q %d (kind %d) event %d who %d (kind %d) which %d "
                                     "u (%.6f, %.6f, %.6f) hP %.9f hQ %.9f\n",P,A.kind,Q,B.kind,e.kind,e.who,W.kind,e.which,
                                     u[0],u[1],u[2],A.h(q),bz?0.:B.h(q));
                    }
                    refuse("star: vertical wall of a track in the envelope");
                }
            }
        }
        Arc bo;
        bo.kind=bz?3:0;bo.P=P;bo.Q=Q;bo.p=std::move(pts);
        bo.xa=xs[0];bo.xb=xs[1];
        size_t mid=bo.p.size()/2;
        P2 t=bo.p[std::min(mid+1,bo.p.size()-1)]-bo.p[mid==bo.p.size()-1?mid-1:mid];
        P2 q=bo.p[mid];
        double l=length(t);
        P2 nl{-t[1]/l,t[0]/l};
        if(bo.p.size()==2 && !project(F,.5*(bo.p[0]+bo.p[1]),nl,.5*l,q) && !project(F,.5*(bo.p[0]+bo.p[1]),nl,2*l,q))
            refuse("star: middle of an intersection curve");
        double f=F(q+1e-7*nl);
        if(!std::isfinite(f)) f=-F(q-1e-7*nl);
        if(bz) bo.left=f>0?P:Q;
        else bo.left=f>0?Q:P;
        bo.right=bo.left==P?Q:P;
        arcs.push_back(std::move(bo));
    };
    auto traverse=[&](size_t start,bool round) {
        std::vector<P2> pts;
        Event ga{};
        const size_t ending=round?R:R;
        for(size_t k2=0;k2<=ending;++k2) {
            size_t i=round?(start+k2)%R:k2;
            if(!round && k2==R) break;
            bool on=k2<R && row[i].status && (round || i+1<R);
            bool was=k2>0 && row[round?(i+R-1)%R:i-1].status;
            if(round && k2==R) on=false;
            if(!round) {
                if(on && i==0 && row[0].g.kind!=4) refuse("star: intersection curve runs out of the grid");
                if(was && !on && i+1==R && row[i].g.kind!=4) refuse("star: intersection curve runs out of the grid");
            }
            if(on && !was) {pts={row[i].p};ga=row[i].g;}
            else if(was && !on) {pts.push_back(row[i].p);created(pts,ga,row[i].g);pts.clear();}
            else if(on) {
                pts.push_back(row[i].p);
                if(row[i].g.kind==5) {created(pts,ga,row[i].g);pts={row[i].p};ga=row[i].g;}
            }
        }
    };
    if(closed) {
        size_t start=R;
        for(size_t i=0;i<R;++i) if(row[i].status!=row[(i+R-1)%R].status) {start=i;break;}
        if(start==R) {
            if(!row[0].status) return;
            // Fully valid loop: start at a cut, otherwise in three pieces.
            size_t sn=R;
            for(size_t i=0;i<R;++i) if(row[i].g.kind==5) {sn=i;break;}
            std::vector<P2> pts;
            if(sn<R) {
                Event ga=row[sn].g;
                pts={row[sn].p};
                for(size_t k2=1;k2<=R;++k2) {
                    size_t i=(sn+k2)%R;
                    pts.push_back(row[i].p);
                    if(row[i].g.kind==5) {created(pts,ga,row[i].g);pts={row[i].p};ga=row[i].g;}
                }
                return;
            }
            for(auto& r:row) pts.push_back(r.p);
            size_t t1=pts.size()/3,t2=2*pts.size()/3;
            Event empty{0,-1,-1,0};
            created(std::vector<P2>(pts.begin(),pts.begin()+long(t1)+1),empty,empty);
            created(std::vector<P2>(pts.begin()+long(t1),pts.begin()+long(t2)+1),empty,empty);
            std::vector<P2> last(pts.begin()+long(t2),pts.end());
            last.push_back(pts.front());
            created(last,empty,empty);
            return;
        }
        traverse(start,true);
        return;
    }
    traverse(0,false);
}

// ------------------------------------------------------------------ G1 edges of the bands
void Star::circles() {
    std::vector<int> k;
    for(size_t c=0;c<st.size();++c) {
        auto& L=st[c];
        if(L.kind!=1 || !L.band) continue;
        for(int e=0;e<2;++e) {
            int S=L.end[e];
            if(S<0) continue;
            V3 re=e==0?L.r0:L.r1;
            V3 C=L.dc*L.e+L.Rc*re;
            double dist=norm(C);
            V3 g=(-1/dist)*C;
            V3 v=instr::abs(dot(L.e,g))<.9?L.e:re;
            V3 gp=unit(v-dot(v,g)*g);
            double pm=dmath::acos(std::min(1.,L.rt/dist));
            auto pt=[&](double psi){return C+(L.rt*dmath::cos(psi))*g+(L.rt*dmath::sin(psi))*gp;};
            auto xy=[&](double psi){return chart_point(pt(psi));};
            const int N=std::max(16,int(std::ceil(2*pm*L.rt/(dist*hK/6))));
            auto valid=[&](double psi) {
                P2 q=xy(psi);
                if(in2(q,q)>1) return false;
                V3 X=pt(psi);
                double z=norm(X);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    if(R.kind==4) {if(drill_mill3(R,X)<-epsf) return false;}
                    else if(R.inner(q) && R.h(q)<z-eps) return false;
                }
                return true;
            };
            struct Step {double psi; int status; int kind;};
            std::vector<Step> row;
            for(int i=0;i<N;++i) {
                double a=-pm+2*pm*i/N,b=-pm+2*pm*(i+1)/N;
                candidates(xy(a),xy(b),k);
                std::vector<std::pair<double,int>> g2;
                auto look=[&](auto f,int kind) {
                    double fa=f(a),fb=f(b);
                    if(!std::isfinite(fa) || !std::isfinite(fb) || (fa<0)==(fb<0)) return;
                    g2.push_back({root([&](double t){double v2=f(t); return std::isfinite(v2)?v2:(fa<0?1.:-1.);},a,b,fa,fb),kind});
                };
                look([&](double t){P2 q=xy(t); return 1-in2(q,q);},0);
                look([&](double t){return in2(xy(t),nc);},5);
                for(int s:k) if(s!=int(c) && s!=S) {
                    auto& R=st[size_t(s)];
                    if(R.kind==4) {look([&](double t){return drill_mill3(R,pt(t));},3);continue;}
                    look([&](double t){return R.h(xy(t))-norm(pt(t));},3);
                    look([&](double t){return R.edge(xy(t));},1);
                    for(int f:R.ends) look([&](double t){return R.endf(f,xy(t));},2);
                }
                std::stable_sort(g2.begin(),g2.end());
                std::vector<double> bound{a};
                for(auto& x:g2) bound.push_back(x.first);
                bound.push_back(b);
                row.push_back({a,valid(.5*(bound[0]+bound[1])),-1});
                for(size_t j=0;j<g2.size();++j)
                    row.push_back({g2[j].first,valid(.5*(bound[j+1]+bound[j+2])),g2[j].second});
            }
            if(row.front().status) refuse("star: vertical wall at the end of a band");
            row.push_back({pm,0,1});
            std::vector<double> psis;
            auto make=[&]() {
                if(L.rt*(psis.back()-psis.front())<1e-7*dist) return;
                Arc bo;
                bo.kind=1;bo.P=int(c);bo.Q=S;bo.end=e;
                for(double p:psis) bo.p.push_back(xy(p));
                if(bo.p.size()==2) bo.p.insert(bo.p.begin()+1,xy(.5*(psis[0]+psis[1])));
                size_t mid=bo.p.size()/2;
                P2 t=bo.p[std::min(mid+1,bo.p.size()-1)]-bo.p[mid-1];
                double l=length(t);
                P2 nl{-t[1]/l,t[0]/l},q=bo.p[mid];
                bool band_left=L.endf(e==0?BAND0:BAND1,q+1e-7*nl)>0;
                bo.left=band_left?int(c):S;
                bo.right=band_left?S:int(c);
                arcs.push_back(std::move(bo));
            };
            for(size_t i=0;i<row.size();++i) {
                bool on=i+1<row.size() && row[i].status,was=i>0 && row[i-1].status;
                if(on && !was) psis={row[i].psi};
                else if(was && !on) {
                    if(row[i].kind==1) refuse("star: vertical wall at the end of a band");
                    psis.push_back(row[i].psi);
                    make();
                } else if(on) {
                    psis.push_back(row[i].psi);
                    if(row[i].kind==5) {make();psis={row[i].psi};}
                }
            }
        }
    }
}

// Distance from O to a parallelogram p + s·u + t·v, (s, t) in [0, 1]².
double distance_parallelogram(V3 p,V3 u,V3 v) {
    auto seg=[&](V3 a,V3 d){double dd=dot(d,d),t=dd>0?std::clamp(-dot(a,d)/dd,0.,1.):0; return norm(a+t*d);};
    double best=std::min({seg(p,u),seg(p,v),seg(p+u,v),seg(p+v,u)});
    V3 nv=cross(u,v);
    double nn2=dot(nv,nv);
    if(nn2>0) {
        // foot point in the plane
        double uu=dot(u,u),uv=dot(u,v),vv=dot(v,v),pu=-dot(p,u),pv=-dot(p,v),D=uu*vv-uv*uv;
        if(D>0) {
            double s=(pu*vv-pv*uv)/D,t=(pv*uu-pu*uv)/D;
            if(s>=0 && s<=1 && t>=0 && t<=1) best=std::min(best,norm(p+s*u+t*v));
        }
    }
    return best;
}

// Distance from O to the solid cylinder with axis T + t·A, t in [0, L], and radius r.
double distance_cylinder(V3 T,V3 A,double L,double r) {
    double t0=-dot(T,A),t=std::clamp(t0,0.,L);
    double rho=norm(T+t0*A),radial=std::max(0.,rho-r);
    return dmath::hypot(t0-t,radial);
}

struct Tool {
    int kind=0;             // 0 cylinder with root fillet, 1 flat cylinder, 2 drill
    V3 t0{},a{};              // tip and axis in the frame of the path
    double L=0,r=0,rc=0,tank=0;
};

}  // namespace

bool star(Shell& s,const Json& o) {
    auto t0=std::chrono::steady_clock::now();
    const bool check=environment_set("WKERN_SWEEP_CHECK");
    // The chain of sweeps, outermost first; only differences with a milling program.
    std::vector<const Json*> sweeping;
    const Json* w=&o;
    const Json* block=nullptr;
    for(;;) {
        auto op=w->field("operation");
        if(op && op->s!="difference") return false;
        auto bw=w->field("motion");
        auto g=w->field("tool");
        auto ws=w->field("workpiece");
        if(!bw || !g || !ws || !is_kind(*bw,"path")) return false;
        if(!is_kind(*g,"cylinder_with_root_fillet") && !is_kind(*g,"cylinder") && !is_kind(*g,"drill")) return false;
        sweeping.push_back(w);
        if(is_kind(*ws,"sweep")) {w=&(*ws)[1];continue;}
        if(!is_kind(*ws,"cylinder")) return false;
        block=ws;
        break;
    }
    // Workpiece: upright cylinder. Everything is shifted so that the center O of the floor lies in the origin, and the
    // result back at the end (a rigid motion).
    const V3 b0=(*block)[1].v3(),b1=(*block)[2].v3()-b0;
    const double Rw=(*block)[3].num();
    if(b1[0]!=0 || b1[1]!=0 || !(b1[2]>0) || !(Rw>0))
        refuse("star: workpiece must be an upright cylinder");
    const double Hw=b1[2],RB=dmath::hypot(Rw,Hw),scale=RB;
    const double tol=1e-12*scale;

    Star S;
    S.check=check;
    S.scale=scale;
    auto& st=S.st;
    std::vector<Track> tracks;
    struct Ring {double R,z; Tool g; int track;};
    std::vector<Ring> rings;
    struct Dive {V3 tip; Tool g;};
    std::vector<Dive> dives;
    struct Bore {V3 a; double r,tip,top,tank; int track;};
    std::vector<Bore> bores;
    double rmin=INFINITE,cmax=0;

    for(const Json* v:sweeping) {
        auto& j=*v->field("tool");
        Tool G;
        V3 p0=j[1].v3(),p1=j[2].v3();
        G.t0=p0;G.L=norm(p1-p0);
        if(!(G.L>0)) refuse("star: tool without length");
        G.a=(1/G.L)*(p1-p0);
        G.r=j[3].num();
        if(is_kind(j,"cylinder_with_root_fillet")) {G.kind=0;G.rc=j[4].num();}
        else if(is_kind(j,"cylinder")) G.kind=1;
        else {
            G.kind=2;
            double angle=j[4].num()*PI/360;
            if(!(angle>0 && angle<PI/2)) refuse("star: apex angle of the drill");
            G.tank=dmath::tan(angle);
        }
        if(!(G.r>0) || G.rc<0 || G.rc>G.r*(1+1e-12)) refuse("star: sizes of the tool");
        const bool sphere=G.kind==0 && instr::abs(G.rc-G.r)<=1e-12*G.r;
        auto& m=*v->field("motion");
        if(m.size()<3) refuse("star: empty path");
        V3 T=m[1].v3()-b0,A=G.a;  // the tip of the cutter (p0 in its description) starts at the first point of the path
        for(size_t i=2;i<m.size();++i) {
            auto& mv=m[i];
            V3 T1=T,A1=A;
            bool shift=is_kind(mv,"translate");
            V3 dv{},k{};
            double angle=0;
            if(shift) {dv=mv[1].v3();T1=T+dv;}
            else if(is_kind(mv,"rotate")) {
                V3 c=mv[1][0].v3()-b0;
                k=unit(mv[1][1].v3());
                angle=mv[2].num()*PI/180;
                if(norm(c-dot(c,k)*k)>tol) refuse("star: rotation axis not through the center of the floor of the workpiece");
                T1=roll(T,k,angle);A1=roll(A,k,angle);
            } else refuse("star: unknown motion in the path");
            // Outside the bounding sphere of the workpiece: nothing. A rotation about an axis through O keeps the
            // distance to O: the distance of the solid cylinder about the axis (which contains every tool) is then
            // exact; for a translation a lower bound.
            double dmin=shift?distance_parallelogram(T,G.L*A,dv)-G.r:distance_cylinder(T,A,G.L,G.r);
            if(dmin>=RB-tol) {T=T1;A=A1;continue;}
            const bool upright=norm(A-V3{0,0,1})<=1e-12;
            if(upright && std::min(T[2],T1[2])>=Hw-tol) {T=T1;A=A1;continue;}
            const bool radial=norm(cross(A,unit(T)))<=1e-9 && dot(A,T)>0;
            if(sphere && radial) {
                double cd=dot(T,A)+G.r;
                rmin=std::min(rmin,G.r);
                if(shift) {
                    if(norm(cross(dv,A))>1e-9*std::max(1.,norm(dv))) refuse("star: ball mill does not shift along its axis");
                    double c1=dot(T1,A)+G.r;
                    Track b;
                    b.kind=1;b.a=A;b.r=G.r;b.cin=std::min(cd,c1);b.top=std::max(cd,c1)-G.r+G.L;
                    tracks.push_back(b);
                    Piece p;
                    p.kind=0;p.c=b.cin*A;p.r=G.r;
                    st.push_back(p);
                    cmax=std::max(cmax,b.cin);
                } else {
                    V3 C0=cd*A;
                    double dc=dot(C0,k);
                    V3 Cp=C0-dc*k;
                    double Rc=norm(Cp);
                    Track b;
                    b.kind=0;b.k=k;b.a0=A;b.Phi=angle;b.full=instr::abs(angle)>=2*PI-1e-12;b.cd=cd;b.r=G.r;b.top=cd-G.r+G.L;
                    tracks.push_back(b);
                    cmax=std::max(cmax,cd);
                    if(Rc<=tol) {Piece p; p.kind=0;p.c=C0;p.r=G.r; st.push_back(p);}
                    else {
                        Piece p;
                        p.kind=1;p.rt=G.r;p.Rc=Rc;
                        V3 r0=(1/Rc)*Cp;
                        if(b.full) {p.e=k;p.dc=dc;p.band=false;}
                        else {
                            if(instr::abs(angle)>=PI-1e-9) refuse("star: rotation of a ball mill between 180 and 360 degrees");
                            p.e=angle>0?k:-1*k;
                            p.dc=dot(C0,p.e);
                            p.band=true;p.Phi=instr::abs(angle);p.r0=r0;p.r1=roll(r0,p.e,p.Phi);
                            Piece e0,e1;
                            e0.kind=0;e0.c=C0;e0.r=G.r;
                            e1.kind=0;e1.c=p.dc*p.e+Rc*p.r1;e1.r=G.r;
                            p.end[0]=int(st.size())+1;p.end[1]=int(st.size())+2;
                            st.push_back(p);st.push_back(e0);st.push_back(e1);
                            T=T1;A=A1;
                            continue;
                        }
                        st.push_back(p);
                    }
                }
            } else if(upright && G.kind==0) {
                if(shift && dv[0]==0 && dv[1]==0) {
                    dives.push_back({T[2]<T1[2]?T:T1,G});
                } else if(!shift && norm(k-V3{0,0,1})<=1e-12 && instr::abs(angle)>=2*PI-1e-12) {
                    double R=dmath::hypot(T[0],T[1]);
                    Track b;
                    b.kind=2;b.R=R;b.z=T[2];b.r=G.r;b.rc=G.rc;b.L=G.L;
                    tracks.push_back(b);
                    rings.push_back({R,T[2],G,int(tracks.size())-1});
                } else refuse("star: upright cutter: only full circuits about the z axis and vertical plunges");
            } else if((G.kind==1 || G.kind==2) && radial && shift) {
                if(norm(cross(dv,A))>1e-9*std::max(1.,norm(dv))) refuse("star: bore not along the axis");
                double ta=dot(T,A),tb=dot(T1,A);
                bores.push_back({A,G.r,std::min(ta,tb),std::max(ta,tb)+G.L,G.kind==2?G.tank:0.,-1});
            } else if(sphere) refuse("star: ball mill with an axis that does not point away from the center");
            else refuse("star: motion of this tool inside the workpiece not supported");
            T=T1;A=A1;
        }
    }
    // Plunges: inside a circuit that starts at the same point (an upright cutter does not get narrower upward).
    for(auto& d:dives) {
        if(d.tip[2]+d.g.L<Hw-tol) refuse("star: cutter does not reach above the workpiece in a plunge");
        bool inner=false;
        for(auto& r:rings) if(instr::abs(dmath::hypot(d.tip[0],d.tip[1])-r.R)<=tol && instr::abs(d.tip[2]-r.z)<=tol &&
                               instr::abs(r.g.r-d.g.r)<=tol && instr::abs(r.g.rc-d.g.rc)<=tol) inner=true;
        if(!inner) refuse("star: vertical plunge without a circuit at the same place");
    }
    // Circuits: merged per height into the trace of overlapping rings.
    std::stable_sort(rings.begin(),rings.end(),[](auto& x,auto& y){return x.z!=y.z?x.z<y.z:x.R<y.R;});
    for(size_t i=0;i<rings.size();) {
        size_t j=i+1;
        while(j<rings.size() && instr::abs(rings[j].z-rings[i].z)<=tol && instr::abs(rings[j].g.r-rings[i].g.r)<=tol &&
              instr::abs(rings[j].g.rc-rings[i].g.rc)<=tol && rings[j].R-rings[j-1].R<=2*rings[i].g.r+tol) ++j;
        const auto& G=rings[i].g;
        double z=rings[i].z,Rin=rings[i].R,Diamond=rings[j-1].R,f=G.r-G.rc;
        if(Rin-G.r<=tol) refuse("star: circuit across the axis");
        if(z<=tol) refuse("star: circuit on the floor");
        Piece vl;
        vl.kind=2;vl.n={0,0,1};vl.d=z;vl.e={0,0,1};vl.lo=Rin-f;vl.hi=Diamond+f;vl.circuit=true;
        st.push_back(vl);
        if(G.rc>0) {
            Piece bi,bu;
            bi.kind=1;bi.e={0,0,1};bi.dc=z+G.rc;bi.Rc=Rin-f;bi.rt=G.rc;bi.arc=-1;bi.circuit=true;
            bu=bi;bu.Rc=Diamond+f;bu.arc=1;
            st.push_back(bi);st.push_back(bu);
        }
        Piece cw;
        cw.kind=3;cw.e={0,0,1};cw.a=Rin-G.r;cw.lo=z+G.rc;cw.hi=z+G.L;cw.circuit=true;
        st.push_back(cw);
        rmin=std::min(rmin,G.r);
        i=j;
    }
    // Boundary of the workpiece.
    {
        Piece tv;
        tv.kind=2;tv.n={0,0,1};tv.d=Hw;
        st.push_back(tv);
        Piece zc;
        zc.kind=3;zc.e={0,0,1};zc.a=Rw;
        st.push_back(zc);
    }
    // Spheres: duplicates dropped, spheres inside a torus or another sphere dropped (a band then loses its end
    // sphere).
    {
        const size_t N=st.size();
        std::vector<int> created(N,-1),same(N,-1);
        for(size_t i=0;i<N;++i) {
            if(st[i].kind!=0) continue;
            for(size_t j=0;j<i;++j) if(st[j].kind==0 && same[j]<0 && norm(st[j].c-st[i].c)<=1e-9*scale &&
                                         instr::abs(st[j].r-st[i].r)<=tol) {same[i]=int(j);break;}
        }
        std::vector<char> away(N,0);
        for(size_t i=0;i<N;++i) {
            if(st[i].kind!=0 || same[i]>=0) continue;
            const V3 c=st[i].c;
            const double r=st[i].r;
            for(size_t j=0;j<N && !away[i];++j) {
                if(j==i) continue;
                auto& T=st[j];
                if(T.kind==0 && same[j]<0 && norm(T.c-c)+r<=T.r+1e-9*scale && (T.r>r+tol || j<i)) away[i]=1;
                if(T.kind==1 && !T.arc) {
                    double ax=dot(c,T.e);
                    V3 pp=c-ax*T.e;
                    double rho=norm(pp);
                    // A band (less than half a revolution) contains the sphere only if that lies entirely inside its
                    // wedge; its own end spheres stick out of the wedge by half.
                    if(T.band && (dot(c,cross(T.e,T.r0))<r || dot(c,cross(T.r1,T.e))<r)) continue;
                    if(dmath::hypot(rho-T.Rc,ax-T.dc)+r<=T.rt+1e-9*scale) away[i]=1;
                }
            }
        }
        std::vector<Piece> rest;
        for(size_t i=0;i<N;++i) {
            if(away[i] || same[i]>=0) continue;
            created[i]=int(rest.size());
            rest.push_back(st[i]);
        }
        auto target=[&](int i)->int {
            if(i<0) return -1;
            int k=same[size_t(i)]>=0?same[size_t(i)]:i;
            return away[size_t(k)]?-1:created[size_t(k)];
        };
        for(auto& p:rest) if(p.kind==1 && p.band) {p.end[0]=target(p.end[0]);p.end[1]=target(p.end[1]);}
        st.swap(rest);
    }
    for(auto& p:st) {
        p.make_ends();
        if(p.kind==0 && norm(p.c)<=p.r+tol) refuse("star: center of the floor inside a cutter");
        if(p.kind==1 && dmath::hypot(p.dc,p.Rc)<=p.rt+tol) refuse("star: center of the floor inside a cutter");
    }
    // Bores: merged per axis; the widest reaches to the envelope.
    struct Group {V3 a; std::vector<Bore> b; int piece=-1;};
    std::vector<Group> groups;
    for(auto& b:bores) {
        if(b.top<RB-tol) refuse("star: bore does not reach outside the workpiece");
        bool done=false;
        for(auto& g:groups) if(norm(g.a-b.a)<=1e-9) {
            bool is_double=false;
            for(auto& x:g.b) if(instr::abs(x.r-b.r)<=tol && instr::abs(x.tip-b.tip)<=tol && instr::abs(x.tank-b.tank)<=1e-12) is_double=true;
            if(!is_double) g.b.push_back(b);
            done=true;
        }
        if(!done) groups.push_back({b.a,{b},-1});
    }
    for(auto& g:groups) {
        std::stable_sort(g.b.begin(),g.b.end(),[](auto& x,auto& y){return x.r>y.r;});
        for(size_t i=1;i<g.b.size();++i)
            if(!(g.b[i].r<g.b[i-1].r-tol) || !(g.b[i].tip<g.b[i-1].tip-tol)) refuse("star: bores on one axis must become narrower and deeper");
        for(auto& b:g.b) {
            Track bn;
            bn.kind=3;bn.a=g.a;bn.r=b.r;bn.tip=b.tip;bn.top=b.top;bn.tank=b.tank;
            tracks.push_back(bn);
        }
        Piece z;
        z.kind=4;z.e=g.a;z.rb=g.b[0].r;z.lo=g.b[0].tip;
        if(g.b[0].tank>0) refuse("star: drill without a counterbore up to the envelope");
        g.piece=int(st.size());
        st.push_back(z);
        z.make_ends();
    }
    for(size_t i=0;i<groups.size();++i) for(size_t j=0;j<i;++j) {
        double hi_=dmath::atan2(groups[i].b[0].r,groups[i].b[0].tip),hj=dmath::atan2(groups[j].b[0].r,groups[j].b[0].tip);
        if(angle3(groups[i].a,groups[j].a)<=hi_+hj) refuse("star: bores too close together");
    }
    if(!(rmin<INFINITE) || !(cmax>0)) refuse("star: no cutter that forms the envelope");
    double maxr=0;
    for(auto& g:groups) maxr=std::max(maxr,g.b[0].r);
    S.eps=2e-14*scale;
    S.epsf=2*std::max(maxr,1.)*S.eps;
    S.hK=std::min(.02,rmin/(16*cmax));

    // Cut through the pole: middle of the largest gap between the longitudes of the features (modulo 180 degrees).
    {
        std::vector<std::pair<double,double>> iv;
        auto length_=[&](V3 u){return dmath::atan2(u[1],u[0]);};
        auto append=[&](double l,double sp) {
            l=std::fmod(l,PI);
            if(l<0) l+=PI;
            iv.push_back({l-sp,l+sp});
            iv.push_back({l-sp+PI,l+sp+PI});
            iv.push_back({l-sp-PI,l+sp-PI});
        };
        for(auto& p:st) {
            if(p.kind==0 && dmath::hypot(p.c[0],p.c[1])>tol) append(length_(p.c),0);
            if(p.kind==1 && p.band) {
                V3 rm=roll(p.r0,p.e,p.Phi/2);
                V3 Cm=p.dc*p.e+p.Rc*rm;
                if(dmath::hypot(Cm[0],Cm[1])>tol) append(length_(Cm),0);
                if(instr::abs(p.e[2])<1-1e-9) append(dmath::atan2(p.e[0],-p.e[1]),0);
            }
            if(p.kind==4) {
                double bf=dmath::atan2(p.rb,p.lo),lat=dmath::asin(std::clamp(p.e[2],-1.,1.));
                double sp=instr::abs(lat)+bf<PI/2-1e-6?dmath::asin(std::min(1.,dmath::sin(bf)/dmath::cos(instr::abs(lat)+bf))):PI;
                append(length_(p.e),1.05*sp);
            }
        }
        std::vector<double> pt;
        for(auto& [a,b]:iv) {pt.push_back(a);pt.push_back(b);}
        std::stable_sort(pt.begin(),pt.end());
        double best_val=-1,choice=PI/7;
        for(size_t i=0;i+1<pt.size();++i) {
            double m=.5*(pt[i]+pt[i+1]);
            if(m<0 || m>=PI) continue;
            bool freeform=true;
            for(auto& [a,b]:iv) if(m>a && m<b) {freeform=false;break;}
            if(freeform && pt[i+1]-pt[i]>best_val) {best_val=pt[i+1]-pt[i];choice=m;}
        }
        // avoid the middles between consecutive features too: take the middle of half the gap
        double lo_=choice-best_val/2,hi_=choice+best_val/2;
        choice=lo_+.25*(hi_-lo_);
        S.tc={dmath::cos(choice),dmath::sin(choice)};
        S.nc={-S.tc[1],S.tc[0]};
        if(check) std::fprintf(stderr,"star: cut at %.6f degrees\n",choice*180/PI);
    }

    S.grid();
    S.traces();
    S.circles();
    auto& bg=S.arcs;
    if(check) std::fprintf(stderr,"star: %zu arcs, %zu crossings in %.2f s\n",bg.size(),S.crossp.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());

    // -------------------------------------------------------------- nodes
    std::vector<Node> kn;
    std::unordered_map<long long,std::vector<int>> raster;
    const double ktol=1e-7,kcell=1e-6;
    double spread_amount=0;
    auto node=[&](P2 p,V3 X)->int {
        long long i=(long long)std::floor(p[0]/kcell),jj=(long long)std::floor(p[1]/kcell);
        for(long long a=-1;a<=1;++a) for(long long b=-1;b<=1;++b) {
            auto it=raster.find((i+a)*1000003LL+(jj+b));
            if(it==raster.end()) continue;
            for(int v:it->second) if(length(kn[size_t(v)].p-p)<ktol) {
                spread_amount=std::max(spread_amount,length(kn[size_t(v)].p-p));
                auto& K=kn[size_t(v)];
                K.p=(1./(K.n+1))*(double(K.n)*K.p+p);
                K.X=(1./(K.n+1))*(double(K.n)*K.X+X);
                ++K.n;
                return v;
            }
        }
        kn.push_back({p,X,1});
        raster[i*1000003LL+jj].push_back(int(kn.size())-1);
        return int(kn.size())-1;
    };
    auto real=[&](const Arc& g){return g.left>=0 && st[size_t(g.left)].kind!=4?g.left:g.right;};
    for(auto& g:bg) {
        int e=real(g);
        g.va=node(g.p.front(),st[size_t(e)].point(g.p.front()));
        g.vb=node(g.p.back(),st[size_t(e)].point(g.p.back()));
    }
    std::vector<int> k;
    auto minimum=[&](P2 q,double& z) {
        S.candidates(q,q,k);
        int s2=S.minimum(q,k,z);
        if(s2<0) refuse("star: no piece above a direction");
        return s2;
    };
    auto real_min=[&](P2 q) {
        S.candidates(q,q,k);
        double z;
        int best=-1;
        z=INFINITE;
        for(int s2:k) if(st[size_t(s2)].inner(q)) {double hv=st[size_t(s2)].h(q); if(hv<z) {z=hv;best=s2;}}
        if(best<0) refuse("star: no piece above a direction");
        return best;
    };
    // Cut: end points on the boundary.
    for(double t:{-1.,1.}) {P2 q=t*S.tc; node(q,st[size_t(real_min(q))].point(q));}
    // Boundary of the domain (the floor).
    const size_t firstEdge=bg.size();
    {
        std::vector<std::pair<double,int>> op;
        for(size_t v=0;v<kn.size();++v) if(instr::abs(length(kn[v].p)-1)<1e-9) op.push_back({dmath::atan2(kn[v].p[1],kn[v].p[0]),int(v)});
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i<op.size();++i) {
            auto [a,va]=op[i];
            auto [b,vb]=op[(i+1)%op.size()];
            if(i+1==op.size()) b+=2*PI;
            double z;
            int lab=minimum({dmath::cos(.5*(a+b)),dmath::sin(.5*(a+b))},z);
            Arc g;
            g.kind=2;g.P=lab;g.left=lab;g.right=-1;
            for(int q=0;q<=8;++q) {
                double t=a+(b-a)*q/8;
                P2 p{dmath::cos(t),dmath::sin(t)};
                g.p.push_back(p);
                double zz;
                int l2=minimum(p,zz);
                if(q>0 && q<8 && l2!=lab) refuse("star: envelope along the floor incomplete");
            }
            g.va=va;g.vb=vb;
            bg.push_back(g);
        }
    }
    // Cut through the pole.
    {
        std::vector<std::pair<double,int>> op;
        for(size_t v=0;v<kn.size();++v) if(instr::abs(in2(kn[v].p,S.nc))<1e-9 && length(kn[v].p)<=1+1e-9)
            op.push_back({in2(kn[v].p,S.tc),int(v)});
        std::stable_sort(op.begin(),op.end());
        for(size_t i=0;i+1<op.size();++i) {
            P2 a=kn[size_t(op[i].second)].p,e=kn[size_t(op[i+1].second)].p;
            double z;
            int lab=minimum(.5*(a+e),z);
            // Only a face that can run around the pole (a piece symmetric about the z axis) is cut; the other faces
            // stay whole, so that no narrow strips arise next to the cut.
            if(!around_z(st[size_t(lab)])) continue;
            for(int q=1;q<8;++q) {double zz; if(minimum(a+(q/8.)*(e-a),zz)!=lab) refuse("star: cut crosses an edge outside a node");}
            Arc g;
            g.kind=4;g.P=lab;g.left=lab;g.right=lab;g.p={a,e};
            g.va=op[i].second;g.vb=op[i+1].second;
            bg.push_back(g);
        }
    }
    if(check) std::fprintf(stderr,"star: %zu nodes, spread %.3g\n",kn.size(),spread_amount);

    // -------------------------------------------------------------- planar graph
    const size_t E=bg.size();
    auto direction_=[&](size_t hh)->double {
        const Arc& g=bg[hh/2];
        bool forward=hh%2==0;
        P2 v=forward?g.p.front():g.p.back();
        P2 w2=v;
        size_t n2=g.p.size();
        for(size_t i=1;i<n2;++i) {
            w2=forward?g.p[i]:g.p[n2-1-i];
            if(length(w2-v)>1e-6) break;
        }
        return dmath::atan2(w2[1]-v[1],w2[0]-v[0]);
    };
    std::vector<std::vector<std::pair<double,size_t>>> out(kn.size());
    for(size_t hh=0;hh<2*E;++hh) {
        const Arc& g=bg[hh/2];
        int v=hh%2==0?g.va:g.vb;
        out[size_t(v)].push_back({direction_(hh),hh});
    }
    for(auto& u:out) std::stable_sort(u.begin(),u.end());
    auto end_node=[&](size_t hh){const Arc& g=bg[hh/2]; return hh%2==0?g.vb:g.va;};
    auto left_label=[&](size_t hh){const Arc& g=bg[hh/2]; return hh%2==0?g.left:g.right;};
    std::vector<size_t> next(2*E);
    for(size_t hh=0;hh<2*E;++hh) {
        auto& u=out[size_t(end_node(hh))];
        size_t t=hh^1,pos=u.size();
        for(size_t i=0;i<u.size();++i) if(u[i].second==t) pos=i;
        if(pos==u.size()) refuse("star: graph not connected");
        next[hh]=u[(pos+u.size()-1)%u.size()].second;
    }
    struct Cycle {std::vector<size_t> h; int label; double area; std::vector<P2> polygon;};
    std::vector<Cycle> cycles;
    std::vector<char> visited(2*E,0);
    for(size_t h0=0;h0<2*E;++h0) if(!visited[h0]) {
        Cycle cy;
        cy.label=left_label(h0);
        size_t hh=h0;
        while(!visited[hh]) {
            visited[hh]=1;
            if(left_label(hh)!=cy.label) {
                if(check) {
                    size_t x=h0;
                    for(int q=0;q<40;++q) {
                        const Arc& g=bg[x/2];
                        P2 a=x%2?g.p.back():g.p.front(),e=x%2?g.p.front():g.p.back();
                        std::fprintf(stderr,"  h%zu kind %d P %d Q %d left %d  (%.9f,%.9f)->(%.9f,%.9f) kn %d->%d\n",x,g.kind,g.P,g.Q,
                                     left_label(x),a[0],a[1],e[0],e[1],x%2?g.vb:g.va,x%2?g.va:g.vb);
                        if(x==hh && q>0) break;
                        x=next[x];
                    }
                }
                refuse("star: conflicting sides of a cell");
            }
            cy.h.push_back(hh);
            const Arc& g=bg[hh/2];
            if(hh%2==0) for(size_t i=0;i+1<g.p.size();++i) cy.polygon.push_back(g.p[i]);
            else for(size_t i=g.p.size()-1;i>0;--i) cy.polygon.push_back(g.p[i]);
            hh=next[hh];
        }
        if(hh!=h0) refuse("star: open cycle in the graph");
        double a=0;
        for(size_t i=0;i<cy.polygon.size();++i) a+=kr2(cy.polygon[i],cy.polygon[(i+1)%cy.polygon.size()]);
        cy.area=a/2;
        cycles.push_back(std::move(cy));
    }
    std::vector<std::vector<size_t>> holes(cycles.size());
    auto inner_polygon=[&](const std::vector<P2>& pg,P2 q) {
        bool in=false;
        for(size_t i=0,j2=pg.size()-1;i<pg.size();j2=i++)
            if((pg[i][1]>q[1])!=(pg[j2][1]>q[1]) &&
               q[0]<(pg[j2][0]-pg[i][0])*(q[1]-pg[i][1])/(pg[j2][1]-pg[i][1])+pg[i][0]) in=!in;
        return in;
    };
    for(size_t i=0;i<cycles.size();++i) {
        auto& cy=cycles[i];
        if(cy.label<0 || cy.area>0) continue;
        size_t best_val=cycles.size();
        for(size_t j2=0;j2<cycles.size();++j2) {
            auto& o2=cycles[j2];
            if(o2.label!=cy.label || !(o2.area>0)) continue;
            if(!inner_polygon(o2.polygon,cy.polygon.front())) continue;
            if(best_val==cycles.size() || o2.area<cycles[best_val].area) best_val=j2;
        }
        if(best_val==cycles.size()) refuse("star: hole without a surrounding face");
        holes[best_val].push_back(i);
    }

    // -------------------------------------------------------------- curves
    auto point3=[&](int v){return kn[size_t(v)].X;};
    std::vector<std::vector<Curve>> parts(E);
    const double lmax=.3*rmin/cmax;
    for(size_t i=0;i<E;++i) {
        Arc& g=bg[i];
        auto& uitk=parts[i];
        if(g.kind==2) {
            const Piece Sb=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            double ta=dmath::atan2(a[1],a[0]),te=dmath::atan2(e[1],e[0]);
            while(te<=ta) te+=2*PI;
            uitk.push_back([Sb,ta,te](double t){double p=ta+t*(te-ta); return Sb.point({dmath::cos(p),dmath::sin(p)});});
            continue;
        }
        if(g.kind==4) {
            const Piece Sb=st[size_t(g.P)];
            P2 a=kn[size_t(g.va)].p,e=kn[size_t(g.vb)].p;
            uitk.push_back([Sb,a,e](double t){return Sb.point(a+t*(e-a));});
            continue;
        }
        if(g.kind==1) {
            const Piece& L=st[size_t(g.P)];
            V3 re=g.end==0?L.r0:L.r1;
            V3 C=L.dc*L.e+L.Rc*re;
            V3 x=unit(-1*C),v=instr::abs(dot(L.e,x))<.9?L.e:re,y=unit(v-dot(v,x)*x);
            auto angle2=[&](int vv){V3 q=point3(vv)-C; return dmath::atan2(dot(q,y),dot(q,x));};
            double a=angle2(g.va),e=angle2(g.vb),r=L.rt;
            uitk.push_back([=](double t){double p=a+t*(e-a); return C+(r*dmath::cos(p))*x+(r*dmath::sin(p))*y;});
            continue;
        }
        std::vector<P2> p=g.p;
        p.front()=kn[size_t(g.va)].p;
        p.back()=kn[size_t(g.vb)].p;
        const Piece A=st[size_t(g.P)];
        const Piece B=st[size_t(g.Q)];
        const bool bz=B.kind==4;
        {
            std::vector<P2> q{p.front()};
            for(size_t k2=1;k2+1<p.size();++k2) if(length(p[k2]-q.back())>1e-7 && length(p[k2]-p.back())>1e-7) q.push_back(p[k2]);
            q.push_back(p.back());
            p.swap(q);
        }
        size_t i0=0;
        while(i0+1<p.size()) {
            size_t j2=i0+1;
            for(size_t k2=i0+2;k2<p.size();++k2) {
                P2 d=p[k2]-p[i0];
                double l=length(d);
                if(l>lmax) break;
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
            double w2=2*dev+.02*l+1e-12;
            P2 nrm{-d[1]/l,d[0]/l};
            bool xs=g.xa && i0==0,xe=g.xb && j2+1==p.size();
            auto projq=[A,B,bz,a,d,l,nrm,w2,xs,xe](double t)->P2 {
                auto F=[&](P2 q){return bz?drill_mill(A,B,q):A.h(q)-B.h(q);};
                double ww=w2;
                if(xs) ww=std::min(ww,.6*t*l);
                if(xe) ww=std::min(ww,.6*(1-t)*l);
                if(!(ww>1e-14)) return t<.5?a:a+d;
                const P2 c=a+t*d;
                if(!bz) {
                    // Newton along the normal with the exact gradient; Brent only if that fails.
                    double sN=0,step=1;
                    for(int it=0;it<10;++it) {
                        P2 q=c+sN*nrm,ga=A.dh(q),gb=B.dh(q);
                        double f=A.h(q)-B.h(q),df=(ga[0]-gb[0])*nrm[0]+(ga[1]-gb[1])*nrm[1];
                        if(!std::isfinite(f+df) || df==0) break;
                        step=f/df;
                        sN-=step;
                        if(!(instr::abs(sN)<=ww)) break;
                        if(instr::abs(step)<=1e-15) return c+sN*nrm;
                    }
                    if(instr::abs(sN)<=ww && instr::abs(step)<=1e-13) return c+sN*nrm;
                }
                P2 u;
                if(!project(F,c,nrm,ww,u)) refuse("star: edge of a cell cannot be followed");
                return u;
            };
            if(!xs && !xe) {
                uitk.push_back([A,projq](double t){return A.point(projq(t));});
                i0=j2;
                continue;
            }
            // Within ~1e-8 of a crossing F is no larger than its rounding noise and the zero set wanders. There the
            // edge follows a cubic Hermite arc: from the crossing (tangent along the branch from the Hessian) to the
            // projected point at distance 3e-5 (derivative with four points).
            struct End {bool on=false; P2 p0{},m0{},p1{},m1{};};
            std::array<End,2> EH;
            const double th=std::min(.25,3e-5/l);
            auto G=[&](P2 q){P2 ga=A.dh(q),gb=B.dh(q); return P2{ga[0]-gb[0],ga[1]-gb[1]};};
            for(int z=0;z<2;++z) {
                if(!(z==0?xs:xe)) continue;
                const double tc=z==0?th:1-th,eps=th/4,ee=1e-6*S.hK;
                End& Z=EH[size_t(z)];
                Z.on=true;
                Z.p0=z==0?a:a+d;
                Z.p1=projq(tc);
                Z.m1=(1/(12*eps))*((-1)*projq(tc+2*eps)+8*projq(tc+eps)+(-8)*projq(tc-eps)+projq(tc-2*eps));
                P2 gx1=G(Z.p0+P2{ee,0}),gx0=G(Z.p0-P2{ee,0}),gy1=G(Z.p0+P2{0,ee}),gy0=G(Z.p0-P2{0,ee});
                double Ah=(gx1[0]-gx0[0])/(2*ee),Ch=(gy1[1]-gy0[1])/(2*ee),Bh=.5*((gy1[0]-gy0[0])+(gx1[1]-gx0[1]))/(2*ee);
                // Branches: the directions v with v·Hv = 0. In the eigenbasis (l1 > 0 > l2) these are e1·sqrt(-l2) ±
                // e2·sqrt(l1).
                const double mid=.5*(Ah+Ch),rad=dmath::hypot(.5*(Ah-Ch),Bh),l1=mid+rad,l2=mid-rad;
                if(!(l1>0 && l2<0)) refuse("star: crossing without two branches");
                const double th0=.5*dmath::atan2(2*Bh,Ah-Ch);
                const P2 e1{dmath::cos(th0),dmath::sin(th0)},e2{-dmath::sin(th0),dmath::cos(th0)};
                P2 r1=instr::sqrt(-l2)*e1+instr::sqrt(l1)*e2,r2=instr::sqrt(-l2)*e1+(-instr::sqrt(l1))*e2;
                r1=(1/length(r1))*r1;r2=(1/length(r2))*r2;
                P2 ch=z==0?Z.p1-Z.p0:Z.p0-Z.p1;
                P2 r=instr::abs(in2(r1,ch))>=instr::abs(in2(r2,ch))?r1:r2;
                if(in2(r,ch)<0) r=(-1)*r;
                if(in2(r,ch)<.9*length(ch)) refuse("star: branch from a crossing deviates from its tangent");
                Z.m0=(length(ch)/th)*r;
            }
            // Hermite arc and projection as separate edges: every piece is smooth, so that the quadrature converges
            // fast.
            auto herm=[A,th](P2 P0,P2 M0,P2 P1,P2 M1)->Curve {
                return [=](double s2) {
                    double s3=s2*s2*s2,ss=s2*s2;
                    return A.point((2*s3-3*ss+1)*P0+((s3-2*ss+s2)*th)*M0+(-2*s3+3*ss)*P1+((s3-ss)*th)*M1);
                };
            };
            const double ta=EH[0].on?th:0.,tb=EH[1].on?1-th:1.;
            if(EH[0].on) uitk.push_back(herm(EH[0].p0,EH[0].m0,EH[0].p1,EH[0].m1));
            uitk.push_back([A,projq,ta,tb](double t){return A.point(projq(ta+t*(tb-ta)));});
            if(EH[1].on) uitk.push_back(herm(EH[1].p1,EH[1].m1,EH[1].p0,EH[1].m0));
            i0=j2;
        }
    }
    if(check) for(size_t i=0;i<E;++i) for(size_t j=0;j<parts[i].size();++j) for(double t:{0.,.5,1.}) {
        V3 X=parts[i][j](t);
        if(!std::isfinite(norm(X))) {
            auto& g=bg[i];
            std::fprintf(stderr,"star: non-finite point on arc %zu (kind %d, P %d kind %d, Q %d) part %zu/%zu t %.1f, p (%.9f, %.9f) -> (%.9f, %.9f)\n",
                         i,g.kind,g.P,g.P>=0?st[size_t(g.P)].kind:-1,g.Q,j,parts[i].size(),t,g.p.front()[0],g.p.front()[1],g.p.back()[0],g.p.back()[1]);
        }
    }
    auto loop=[&](const std::vector<size_t>& hs) {
        Loop l;
        for(size_t hh:hs) {
            auto& d=parts[hh/2];
            if(hh%2==0) for(auto& f:d) l.push_back(f);
            else for(auto it=d.rbegin();it!=d.rend();++it) l.push_back(around(*it));
        }
        return l;
    };
    // -------------------------------------------------------------- faces of the envelope
    size_t top_faces=0;
    int bottom_face=-1;
    std::map<int,int> drill_cycle;
    for(size_t i=0;i<cycles.size();++i) {
        auto& cy=cycles[i];
        if(cy.label<0) {
            if(bottom_face>=0) refuse("star: floor in several parts");
            bottom_face=int(i);
            continue;
        }
        if(!(cy.area>0)) continue;
        const Piece& P=st[size_t(cy.label)];
        if(P.kind==4) {
            if(drill_cycle.count(cy.label)) refuse("star: footprint of a bore in several parts");
            if(!holes[i].empty()) refuse("star: footprint of a bore with an island");
            drill_cycle[cy.label]=int(i);
            continue;
        }
        if(P.circuit) refuse("star: earlier operation visible in the envelope (G1 edges of a circuit are missing)");
        std::vector<Loop> hole;
        for(size_t g2:holes[i]) hole.push_back(loop(cycles[g2].h));
        if(P.kind==0) s.trim({"sphere",P.c,perpendicular(unit(P.c)),P.r,0},false,loop(cy.h),hole);
        else if(P.kind==1) s.trim(torus(P.dc*P.e,P.e,P.Rc,P.rt),false,loop(cy.h),hole);
        else if(P.kind==2) s.face(loop(cy.h),hole);
        else s.trim(cylinder({0,0,0},P.e,P.a),true,loop(cy.h),hole);
        ++top_faces;
    }
    if(bottom_face<0) refuse("star: floor is missing");
    s.face(loop(cycles[size_t(bottom_face)].h));
    // -------------------------------------------------------------- bores
    for(auto& g:groups) {
        auto it=drill_cycle.find(g.piece);
        if(it==drill_cycle.end()) refuse("star: bore does not touch the envelope");
        auto& cy=cycles[size_t(it->second)];
        const V3 a=g.a,w1=perpendicular(a),w2=cross(a,w1);
        auto psi=[&](V3 X){return dmath::atan2(dot(X,w2),dot(X,w1));};
        auto circle_point=[&](double ax,double r,double p){return ax*a+(r*dmath::cos(p))*w1+(r*dmath::sin(p))*w2;};
        // The floor lies below the envelope.
        const double f1=g.b[0].tip,r1=g.b[0].r;
        for(int q=0;q<=32;++q) {
            V3 X=q<32?circle_point(f1,r1,2*PI*q/32):f1*a;
            P2 qq=chart_point(X);
            double z;
            int lab=real_min(qq);
            z=st[size_t(lab)].h(qq);
            if(!(norm(X)<z-1e-9*scale)) refuse("star: floor of a bore cuts the envelope");
        }
        // Seam points: two nodes of the footprint, as opposite as possible.
        std::vector<int> kv;
        for(size_t hh:cy.h) kv.push_back(bg[hh/2].va==bg[hh/2].vb?bg[hh/2].va:(hh%2==0?bg[hh/2].va:bg[hh/2].vb));
        if(kv.size()<2) refuse("star: footprint of a bore without nodes");
        size_t ia=0,ib=1;
        double best=-1;
        for(size_t x=0;x<kv.size();++x) for(size_t y=x+1;y<kv.size();++y) {
            double dpsi=instr::abs(std::remainder(psi(point3(kv[x]))-psi(point3(kv[y])),2*PI));
            if(dpsi>best) {best=dpsi;ia=x;ib=y;}
        }
        if(best<.5) refuse("star: footprint of a bore too small");
        // Half loops of the footprint: from seam point ia to ib and back, in the direction of the cycle.
        std::vector<size_t> part[2];
        int flank=0;
        for(size_t x=0;x<cy.h.size();++x) {
            size_t idx=(ia+x)%cy.h.size();
            if(idx==ib) flank=1;
            part[flank].push_back(cy.h[idx]);
        }
        const double pa=psi(point3(kv[ia])),pb=psi(point3(kv[ib]));
        auto arc=[&](double ax,double r,double p0,double p1) {
            return Curve([=](double t){double p=p0+t*(p1-p0); return ax*a+(r*dmath::cos(p))*w1+(r*dmath::sin(p))*w2;});
        };
        // psi runs along with the cycle (counter-clockwise seen from outside).
        double pb2=pb;
        while(pb2<=pa) pb2+=2*PI;
        double pa2=pa+2*PI;
        // Profile: walls and floors from outside to inside.
        double upper_r=r1,ax=f1;
        // topmost wall
        for(int h2=0;h2<2;++h2) {
            Loop l=loop(part[h2]);
            double from=h2==0?pa:pb2,until=h2==0?pb2:pa2;
            V3 Xt=h2==0?point3(kv[ib]):point3(kv[ia]);
            V3 Xs=h2==0?point3(kv[ia]):point3(kv[ib]);
            l.push_back(line(Xt,circle_point(f1,r1,until)));
            l.push_back(arc(f1,r1,until,from));
            l.push_back(line(circle_point(f1,r1,from),Xs));
            s.trim(cylinder({0,0,0},a,r1),false,l);
        }
        for(size_t i=1;i<=g.b.size();++i) {
            const bool last=i==g.b.size();
            double rn=last?0:g.b[i].r;
            const Bore& previous=g.b[i-1];
            // floor at height ax between rn and upper_r (for a drill without a next one: cone)
            if(last && previous.tank>0) break;
            Loop outer{arc(ax,upper_r,pa,pb2),arc(ax,upper_r,pb2,pa2)};
            if(rn>0) s.face(outer,{{arc(ax,rn,pa2,pb2),arc(ax,rn,pb2,pa)}});
            else s.face(outer);
            if(last) break;
            const Bore& b=g.b[i];
            double fc=b.tank>0?b.tip+b.r/b.tank:b.tip;
            if(fc>ax-tol) refuse("star: tip of a drill above the previous floor");
            for(int h2=0;h2<2;++h2) {
                double from=h2==0?pa:pb2,until=h2==0?pb2:pa2;
                Loop l{arc(ax,rn,from,until),line(circle_point(ax,rn,until),circle_point(fc,rn,until)),arc(fc,rn,until,from),
                      line(circle_point(fc,rn,from),circle_point(ax,rn,from))};
                s.trim(cylinder({0,0,0},a,rn),false,l);
            }
            upper_r=rn;ax=fc;
            if(b.tank>0) {
                const bool end=i+1==g.b.size();
                if(!end) refuse("star: drill with another bore below it");
                V3 top=b.tip*a;
                for(int h2=0;h2<2;++h2) {
                    double from=h2==0?pa:pb2,until=h2==0?pb2:pa2;
                    Loop l{arc(fc,rn,from,until),line(circle_point(fc,rn,until),top),line(top,circle_point(fc,rn,from))};
                    s.trim(cone(fc*a,a,rn,dmath::atan(b.tank)),false,l);
                }
                break;
            }
        }
    }
    // -------------------------------------------------------------- coverage check
    {
        std::vector<std::vector<int>> per(size_t(S.nn)*size_t(S.nn));
        for(size_t b=0;b<tracks.size();++b) {
            auto& B=tracks[b];
            V3 m{0,0,1};
            double wk=PI;
            if(B.kind==0) {
                if(B.full) {
                    double el=dmath::asin(std::clamp(dot(B.a0,B.k),-1.,1.));
                    m=B.k;wk=std::min(PI,PI/2-instr::abs(el)+dmath::asin(std::min(1.,B.r/B.cd))+.01);
                    if(el<0) m=-1*m;
                } else {
                    V3 am=roll(B.a0,B.k,B.Phi/2);
                    m=am;wk=angle3(B.a0,am)+dmath::asin(std::min(1.,B.r/B.cd))+.01;
                }
            } else if(B.kind==1) {m=B.a;wk=dmath::asin(std::min(1.,B.r/B.cin))+.01;}
            else if(B.kind==3) {m=B.a;wk=dmath::atan2(B.r,B.tip)+.01;}
            int i0,i1,j0,j1;
            S.cap_cell(m,wk,i0,i1,j0,j1);
            for(int j=j0;j<=j1;++j) for(int i=i0;i<=i1;++i) {
                size_t c=size_t(j*S.nn+i);
                if(B.kind==2 || angle3(S.cm[c],m)<=wk+S.cw[c]) per[c].push_back(int(b));
            }
        }
        size_t tests=0;
        for(size_t i=0;i<cycles.size();++i) {
            auto& cy=cycles[i];
            if(cy.label<0 || st[size_t(cy.label)].kind==4) continue;
            const Piece& P=st[size_t(cy.label)];
            size_t step=std::max<size_t>(1,cy.polygon.size()/40);
            for(size_t q=0;q<cy.polygon.size();q+=step) {
                P2 qq=cy.polygon[q];
                if(in2(qq,qq)>1) qq=(1/length(qq))*qq;
                V3 u=direction(qq);
                double G=P.hu(u);
                double out_=INFINITE;
                if(u[2]>0) out_=Hw/u[2];
                double rho=dmath::hypot(u[0],u[1]);
                if(rho>0) out_=std::min(out_,Rw/rho);
                int c=S.grid_cell(qq);
                if(c<0) continue;
                for(int j=0;j<16;++j) {
                    double r=G+(out_-G)*(j+.5)/16;
                    V3 X=r*u;
                    bool ok=false;
                    for(int b:per[size_t(c)]) if(tracks[size_t(b)].contains(X)) {ok=true;break;}
                    ++tests;
                    if(!ok) {
                        if(check) std::fprintf(stderr,"star: not covered (%.6f, %.6f, %.6f)\n",X[0],X[1],X[2]);
                        refuse("star: cutters do not remove everything above the envelope (not star-shaped)");
                    }
                }
            }
        }
        if(check) std::fprintf(stderr,"star: coverage at %zu points\n",tests);
    }
    if(norm(b0)>0) {
        for(auto& p:s.points) p=p+b0;
        for(auto& r:s.edges) {auto f=r.f; r.f=[f,b0](double t){return f(t)+b0;};}
        for(auto& v:s.faces) v.d.c=v.d.c+b0;
    }
    if(check) std::fprintf(stderr,"star: %zu upper faces, %zu faces, %zu edges in %.2f s\n",top_faces,
                           s.faces.size(),s.edges.size(),
                           std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    (void)firstEdge;
    return true;
}
}
