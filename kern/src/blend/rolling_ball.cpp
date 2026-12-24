#include "blend/rolling_ball.h"
#include "blend/carriers.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include "filter.h"
#include "core/libm.h"
#include "core/threads.h"
#include "nurbs/box_tree.h"

// Filleting with a rolling ball (see blend/rolling_ball.h).
namespace wkern::rolling_ball {
namespace {
constexpr double pi=3.14159265358979323846;
constexpr double none=std::numeric_limits<double>::quiet_NaN();
P one(P a) { double l=norm(a); require(l>0,"fillet: zero direction"); return a/l; }
std::string number(double x) { char b[32]; std::snprintf(b,sizeof b,"%.6g",x); return b; }

using box_tree::Box;
// Bounding box of a curve: of a line from its ends, otherwise the extremes per axis refined between samples.
Box box(const Curve& k) {
    if (k.g==1 && k.p.size()==2) {
        Box d;
        d.take(k(0)); d.take(k(1));
        return d;
    }
    const int n=128;
    std::vector<P> m(n+1);
    for (int i=0;i<=n;++i) m[i]=k(double(i)/n);
    Box d;
    auto axis=[](P p,int a) { return a==0?p.x:a==1?p.y:p.z; };
    for (int a=0;a<3;++a) for (int s:{-1,1}) {
        int b=0;
        for (int i=1;i<=n;++i) if (s*axis(m[i],a)>s*axis(m[b],a)) b=i;
        double lo=std::max(0.,(b-1.)/n),hi=std::min(1.,(b+1.)/n);
        for (int it=0;it<100;++it) {
            double x=lo+(hi-lo)/3,y=hi-(hi-lo)/3;
            if (s*axis(k(x),a)>s*axis(k(y),a)) hi=y; else lo=x;
        }
        double w=std::max(s*axis(m[b],a),s*axis(k((lo+hi)/2),a))*s;
        if (s<0) { if (a==0) d.lo.x=w; else if (a==1) d.lo.y=w; else d.lo.z=w; }
        else { if (a==0) d.hi.x=w; else if (a==1) d.hi.y=w; else d.hi.z=w; }
    }
    return d;
}

// The boxes of the edges, made once and only for an edge that can have the box asked for.
class EdgeBoxes {
public:
    explicit EdgeBoxes(const Hull& r):r_(r),made_(r.edges.size()) {}
    const Box& of(int i) {
        auto& d=made_[std::size_t(i)];
        if (!d) d=box(r_.edges[std::size_t(i)].k);
        return *d;
    }
    // Does edge i lie in [low, high], enlarged by t? Its ends lie in its box: with one of them outside, the box is not needed.
    bool within(int i,P low,P high,double t) {
        const Curve& k=r_.edges[std::size_t(i)].k;
        const Box room{low,high};
        if (!box_tree::at(room,k(0),t) || !box_tree::at(room,k(1),t)) return false;
        const Box& d=of(i);
        return box_tree::at(room,d.lo,t) && box_tree::at(room,d.hi,t);
    }
    // Is [low, high] the box of edge i, within t?
    bool same(int i,P low,P high,double t) {
        return within(i,low,high,t) && norm(of(i).lo-low)<=t && norm(of(i).hi-high)<=t;
    }
private:
    const Hull& r_;
    std::vector<std::optional<Box>> made_;
};

struct Normal { P q,n; }; // foot point and outward normal
Normal exterior(const Face& f,P c,P hint) {
    P n;
    P q=f.d.foot(c,n,hint);
    return {q,f.sense?n:n*-1.};
}
double distance_until(const Face& f,P x) { auto a=exterior(f,x,x); return dot(x-a.q,a.n); }

// A planar surface perpendicular to an axis: that axis (0, 1, 2), with s the outward normal along it (1 or -1);
// otherwise -1.
int axis_of(const Face& F,int& s) {
    if (F.d.kind!=Surface::plane) return -1;
    const double z[3]={F.d.z.x,F.d.z.y,F.d.z.z};
    int axis=-1;
    for (int i=0;i<3;++i) if (z[i]!=0) { if (axis>=0) return -1; axis=i; }
    if (axis<0) return -1;
    s=(z[axis]>0)==F.sense?1:-1;
    return axis;
}
double coord(P p,int i) { return i==0?p.x:i==1?p.y:p.z; }
// The center of a ball of radius r on side sigma of planar surfaces perpendicular to different axes lies along each of
// those axes at o_i + s sigma r: an exact sum of two doubles, rounded once (IEEE 754), so the nearest double. Every
// fillet that touches such a plane thus gets the same coordinate along that axis, and a plane shifted by r (o_i - s r)
// falls exactly on it: coincidence that holds in the exact geometry also holds in doubles (one rounding of the same
// exact value, Yap 1997: exact construction, no expansion needed here). The Newton iteration below reaches that value
// to a few ulps, but differently per fillet.
double shifted(const Face& F,int axis,int s,double sigma,double r) { return coord(F.d.o,axis)+(s*sigma)*r; }

// Center of the ball that touches both faces in the transverse plane (e,T).
bool roll(const Face& A,const Face& B,double r,double sigma,P e,P T,P& c,double scale) {
    {
        int sa=0,sb=0;
        const int ia=axis_of(A,sa),ib=axis_of(B,sb);
        if (ia>=0 && ib>=0 && ia!=ib) {
            // Two planes perpendicular to different axes: two coordinates exact (see shifted), the third from the
            // transverse plane T.(c - e) = 0, exact as a fraction and rounded once. The same condition on the
            // determinant as the iteration.
            const P nA=exterior(A,c,e).n,nB=exterior(B,c,e).n;
            if (!(std::abs(dot(nA,cross(nB,T)))>=1e-14)) return false;
            const int k=3-ia-ib;
            double x[3];
            x[ia]=shifted(A,ia,sa,sigma,r);
            x[ib]=shifted(B,ib,sb,sigma,r);
            const double t[3]={T.x,T.y,T.z},ev[3]={e.x,e.y,e.z};
            if (t[ia]==0 && t[ib]==0) x[k]=ev[k];
            else {
                using algebra::filter::binary;
                const algebra::Fraction w=binary(t[0])*binary(ev[0])+binary(t[1])*binary(ev[1])+binary(t[2])*binary(ev[2])-
                                       binary(t[ia])*binary(x[ia])-binary(t[ib])*binary(x[ib]);
                x[k]=(w/binary(t[k])).value();
            }
            c={x[0],x[1],x[2]};
            return true;
        }
    }
    for (int it=0;it<60;++it) {
        auto a=exterior(A,c,e),b=exterior(B,c,e);
        double f[3]={dot(c-a.q,a.n)-sigma*r,dot(c-b.q,b.n)-sigma*r,dot(T,c-e)};
        P row[3]={a.n,b.n,T};
        double det=dot(row[0],cross(row[1],row[2]));
        if (!(std::abs(det)>=1e-14)) return false;
        P k0=cross(row[1],row[2]),k1=cross(row[2],row[0]),k2=cross(row[0],row[1]);
        P d=(k0*-f[0]+k1*-f[1]+k2*-f[2])/det;
        c=c+d;
        if (norm(d)<1e-15*scale) break;
    }
    auto a=exterior(A,c,e),b=exterior(B,c,e);
    return std::abs(dot(c-a.q,a.n)-sigma*r)<1e-10*scale && std::abs(dot(c-b.q,b.n)-sigma*r)<1e-10*scale &&
           std::abs(dot(T,c-e))<1e-10*scale;
}
// Center of the ball that touches three faces.
bool corner_sphere(const std::array<const Face*,3>& f,double r,double sigma,P v,P& c,double scale) {
    {
        // Three planes perpendicular to the three axes: every coordinate exact (see shifted).
        int s[3]={0,0,0},axis[3];
        for (int i=0;i<3;++i) axis[i]=axis_of(*f[i],s[i]);
        if (axis[0]>=0 && axis[1]>=0 && axis[2]>=0 && axis[0]!=axis[1] && axis[1]!=axis[2] && axis[0]!=axis[2]) {
            double x[3];
            for (int i=0;i<3;++i) x[axis[i]]=shifted(*f[i],axis[i],s[i],sigma,r);
            c={x[0],x[1],x[2]};
            return true;
        }
    }
    for (int it=0;it<60;++it) {
        Normal a[3];
        double g[3];
        for (int i=0;i<3;++i) { a[i]=exterior(*f[i],c,v); g[i]=dot(c-a[i].q,a[i].n)-sigma*r; }
        double det=dot(a[0].n,cross(a[1].n,a[2].n));
        if (std::abs(det)<1e-12) return false;
        P k0=cross(a[1].n,a[2].n),k1=cross(a[2].n,a[0].n),k2=cross(a[0].n,a[1].n);
        P d=(k0*-g[0]+k1*-g[1]+k2*-g[2])/det;
        c=c+d;
        if (norm(d)<1e-15*scale) break;
    }
    for (int i=0;i<3;++i) {
        auto a=exterior(*f[i],c,v);
        if (std::abs(dot(c-a.q,a.n)-sigma*r)>1e-10*scale) return false;
    }
    return true;
}
P start_sphere(const std::array<const Face*,3>& f,double r,double s,P v) {
    P n[3];
    for (int j=0;j<3;++j) n[j]=exterior(*f[j],v,v).n;
    double det=dot(n[0],cross(n[1],n[2]));
    require(std::abs(det)>1e-9,"fillet: corner with parallel faces");
    return v+(cross(n[1],n[2])+cross(n[2],n[0])+cross(n[0],n[1]))*(s*r/det);
}

// Rational Bézier also outside [0,1]: de Casteljau in homogeneous coordinates, with the exact derivative to s (the
// difference of the two points at the penultimate level).
P casteljau(const Curve& b,double s,P* derivative=nullptr) {
    std::vector<std::array<double,4>> h(b.p.size());
    for (std::size_t i=0;i<b.p.size();++i) {
        double w=b.w.empty()?1:b.w[i];
        h[i]={b.p[i].x*w,b.p[i].y*w,b.p[i].z*w,w};
    }
    const std::size_t n=h.size()-1;
    std::array<double,4> d{0,0,0,0};
    for (std::size_t r=1;r<=n;++r) {
        if (r==n) for (int c=0;c<4;++c) d[c]=double(n)*(h[1][c]-h[0][c]);
        for (std::size_t i=0;i+r<h.size();++i)
            for (int c=0;c<4;++c) h[i][c]=h[i][c]*(1-s)+h[i+1][c]*s;
    }
    P p{h[0][0]/h[0][3],h[0][1]/h[0][3],h[0][2]/h[0][3]};
    if (derivative) *derivative=(P{d[0],d[1],d[2]}-p*d[3])/h[0][3];
    return p;
}
// Chord of a curve around t, within [0, 1]: direction and speed without the derivative at the end point (zero with a
// double end pole, as in approximated intersection lines).
P chord(const Curve& k,double t,double h=1e-3) {
    double a=std::max(0.,t-h),b=std::min(1.,t+h);
    return (k(b)-k(a))/(b-a);
}
// Unit tangent of an edge between two faces: the cross product of their normals (exact on the intersection line),
// directed like the curve; between tangent faces the chord.
P tangent(const Curve& k,double t,const std::function<P(P)>& cross_n) {
    P c=chord(k,t);
    if (cross_n) {
        P n=cross_n(k(t));
        if (norm(n)>1e-7) return dot(n,c)<0?one(n)*-1.:one(n);
    }
    return one(c);
}

// Guiding edge. A line or conic is extended beyond its ends with its first and last Bézier piece (a circle stays on
// the circle). Any other curve is replaced by a smooth curve on its arc length that continues beyond the ends along
// the intersection line of the two (extended) surfaces over the given length: one fit of degree 7, so that the family
// of transverse planes (and so the rolling-ball face) stays smooth through the end points too. That the guide is not
// exact does not matter: the balls are computed in every transverse plane exactly against the surfaces.
struct Guide {
    Curve k,head,tail,smooth;
    double a=1,b=0,gem=1,e0=0,e1=0;
    bool bez[2]={true,true};
    P v[2],T[2];
    std::function<P(P)> cross_n;
    std::function<P(P,P)> slice; // point on both surfaces in the plane through x perpendicular to T
    std::function<bool(P,P,P&)> slice_from; // likewise, Newton from the given point
    // Chord guide: the point of the intersection line of both surfaces in the plane perpendicular to the chord of the
    // edge, at distance tau x chord from the start. Exact, analytic in tau and through both end points; valid as long
    // as the intersection line crosses those planes everywhere.
    bool chord_guide=false;
    P k0,kd; double kl=0;
    std::vector<std::pair<double,double>> ktab; // (tau of k(t), t) ascending
    // Axis guide: the same in the planes through the axis of a surface of revolution (cylinder, cone or torus) of one
    // of the two faces, at angle f0 + tau df about that axis; for an edge that runs around the axis and does not
    // follow the chord (the edge around the semicircular end of a wall).
    bool axis_guide=false;
    P ao,ax,ay,az; double f0=0,df=0;
    // The transverse plane of the guide at tau: a point and the normal in the running direction.
    P face_o(double tau) const { return axis_guide?ao:k0+kd*(tau*kl); }
    P face_n(double tau) const {
        if (!axis_guide) return kd;
        const double f=f0+tau*df;
        return (ay*dmath::cos(f)-ax*dmath::sin(f))*(df>0?1.:-1.);
    }
    // p rotated about the axis by angle h.
    P rotate_around(P p,double h) const {
        const P q=p-ao,w=q-az*dot(q,az);
        return ao+az*dot(q,az)+w*dmath::cos(h)+cross(az,w)*dmath::sin(h);
    }
    Guide(const Curve& r,std::function<P(P)> kn,std::function<P(P,P)> sn={},double extend=0,
         std::function<bool(P,P,P&)> sv={},const std::vector<std::pair<P,P>>& axes={})
        :k(r),cross_n(std::move(kn)),slice(std::move(sn)),slice_from(std::move(sv)) {
        for (double x:k.k) if (x>1e-12 && x<1-1e-12) { a=std::min(a,x); b=std::max(b,x); }
        if (a>b) { a=1; b=0; }
        head=subcurve(k,0,a);
        tail=subcurve(k,b,1);
        double l=0;
        for (int i=0;i<64;++i) l+=norm(k((i+1)/64.)-k(i/64.));
        gem=std::max(l,1e-300);
        for (int z=0;z<2;++z) {
            double d=norm(k.touch(z).second),c=norm(chord(k,z,1e-4));
            bez[z]=k.g<=2 && d>.5*c && d<2*c && c>.1*gem; // line or conic: exactly extendable
            T[z]=tangent(k,z,cross_n);
            v[z]=T[z]*gem;
        }
        if (!bez[0] || !bez[1]) {
            make_chord(extend);
            for (auto& [o,z]:axes) if (!chord_guide) make_axis(o,z,extend);
            if (!chord_guide) make_smooth(extend);
        }
    }
    // Starting point for the chord guide at tau: the edge point with the same chord distance, outside the edge along
    // the end tangent (the axis guide: the end point rotated about the axis).
    P chord_start(double tau) const {
        if (axis_guide && tau<=ktab.front().first) return rotate_around(k(0),(tau-ktab.front().first)*df);
        if (axis_guide && tau>=ktab.back().first) return rotate_around(k(1),(tau-ktab.back().first)*df);
        if (tau<=ktab.front().first) return k(0)+T[0]*((tau-ktab.front().first)*kl/std::max(1e-300,dot(T[0],kd)));
        if (tau>=ktab.back().first) return k(1)+T[1]*((tau-ktab.back().first)*kl/std::max(1e-300,dot(T[1],kd)));
        auto it=std::lower_bound(ktab.begin(),ktab.end(),std::make_pair(tau,-1e300));
        auto p=std::prev(it);
        double t=p->second+(it->second-p->second)*(tau-p->first)/(it->first-p->first);
        return k(t);
    }
    bool chord_point(double tau,P& out) const {
        P x=chord_start(tau);
        return slice_from(face_o(tau),face_n(tau),x) && (out=x,true);
    }
    void make_chord(double extend) {
        if (!slice_from || !cross_n) return;
        k0=k(0);
        P d=k(1)-k(0);
        kl=norm(d);
        if (!(kl>1e-9*gem)) return; // closed or almost closed edge
        kd=d/kl;
        const int N=512;
        double previous=-1e300;
        for (int i=0;i<=N;++i) {
            double t=double(i)/N;
            double tau=dot(k(t)-k0,kd)/kl;
            if (!(tau>previous)) return; // not monotone along the chord
            previous=tau;
            ktab.push_back({tau,t});
            if (dot(tangent(k,t,cross_n),kd)<.2) return;
        }
        e0=bez[0]?0:std::min(1.,extend/kl);
        e1=bez[1]?0:std::min(1.,extend/kl);
        check_extension();
        chord_guide=true;
    }
    // Check the extension: the intersection line must exist and keep crossing the transverse planes.
    void check_extension() {
        for (int i=0;i<=16;++i) {
            for (double tau:{-e0*i/16.,1+e1*i/16.}) {
                P q;
                if (!chord_point(tau,q)) { if (tau<0) e0=e0*(i-1)/16.; else e1=e1*(i-1)/16.; continue; }
                P n=cross_n(q);
                if (norm(n)<1e-7 || std::abs(dot(one(n),face_n(tau)))<.2) { if (tau<0) e0=e0*(i-1)/16.; else e1=e1*(i-1)/16.; }
            }
        }
    }
    // Axis guide about the axis (o, z): the angle about the axis must be strictly monotone along the edge (less than a
    // full turn) and the edge must cross the planes through the axis everywhere.
    void make_axis(P o,P z,double extend) {
        if (!slice_from || !cross_n || !(norm(z)>0)) return;
        z=one(z);
        P q0=k(0)-o;
        q0=q0-z*dot(q0,z);
        if (!(norm(q0)>1e-6*gem)) return;
        const P ex=one(q0),ey=cross(z,ex);
        const int N=512;
        std::vector<std::pair<double,double>> tab;
        double previous=0,radius=0;
        for (int i=0;i<=N;++i) {
            const double t=double(i)/N;
            const P q=k(t)-o,w=q-z*dot(q,z);
            const double rho=norm(w);
            if (!(rho>1e-6*gem)) return; // the edge touches the axis
            double h=dmath::atan2(dot(q,ey),dot(q,ex));
            while (h-previous>pi) h-=2*pi;
            while (h-previous<-pi) h+=2*pi;
            if (i>0 && !((h-previous)*(tab.size()>1?tab.back().first-tab.front().first:h-previous)>0)) return;
            previous=h;
            tab.push_back({h,t});
            radius+=rho/(N+1);
            if (std::abs(dot(tangent(k,t,cross_n),cross(z,w/rho)))<.2) return;
        }
        const double total=tab.back().first;
        if (!(std::abs(total)>1e-6) || std::abs(total)>2*pi*(1-1e-6)) return;
        axis_guide=true; ao=o; az=z; ax=ex; ay=ey; f0=0; df=total;
        ktab.clear();
        for (auto& [h,t]:tab) ktab.push_back({h/total,t});
        // Extension over the requested arc length, together less than a full turn.
        const double L=std::abs(total)*radius,rest=std::max(0.,(2*pi*.95-std::abs(total))/(2*std::abs(total)));
        e0=bez[0]?0:std::min({1.,extend/L,rest});
        e1=bez[1]?0:std::min({1.,extend/L,rest});
        check_extension();
        chord_guide=true;
    }
    // Parameter of the smooth guide at t (t = 0 and 1 at the end points of the edge).
    double smooth_u(double t) const { return (t+e0)/(1+e0+e1); }
    bool in_smooth(double t) const { return !smooth.p.empty() && t>=-e0 && t<=1+e1; }
    // The last point and the last tangent: a fillet asks for them at the same t again and again (mid, row, touch), and
    // with the chord guide every point costs an intersection of both surfaces. After construction the guide no longer
    // changes; the key is the bit pattern of t.
    mutable bool point_known=false,touch_known=false;
    mutable double point_t=0,touch_t=0;
    mutable P point_w,touch_w;
    static bool same_t(double a,double b) { return std::memcmp(&a,&b,sizeof a)==0; }
    P point(double t) const {
        if (point_known && same_t(point_t,t)) return point_w;
        const P q=point_calc(t);
        point_known=true; point_t=t; point_w=q;
        return q;
    }
    P touch(double t) const {
        if (touch_known && same_t(touch_t,t)) return touch_w;
        const P q=touch_calc(t);
        touch_known=true; touch_t=t; touch_w=q;
        return q;
    }
    P point_calc(double t) const {
        if (chord_guide && t>=-e0 && t<=1+e1) {
            if (t==0) return k(0);
            if (t==1) return k(1);
            P q;
            if (chord_point(t,q)) return q;
            throw Unsupported("fillet: intersection line of the surfaces cannot be followed along the chord");
        }
        if (in_smooth(t)) return smooth(std::clamp(smooth_u(t),0.,1.));
        if (t>=0 && t<=1) return k(t);
        int z=t<0?0:1;
        if (bez[z]) return t<0?casteljau(head,t/a):casteljau(tail,(t-b)/(1-b));
        P x=k(z)+v[z]*(t-z);
        return slice?slice(x,T[z]):x;
    }
    P touch_calc(double t) const {
        int z=t<0?0:1;
        if (chord_guide && t>=-e0 && t<=1+e1) {
            P n=cross_n(point(t));
            const P r=face_n(t);
            if (norm(n)>1e-7) return dot(n,r)<0?one(n)*-1.:one(n);
            return r;
        }
        if (in_smooth(t)) {
            double u=std::clamp(smooth_u(t),0.,1.);
            P c=chord(smooth,u);
            if (cross_n) {
                P n=cross_n(smooth(u));
                if (norm(n)>1e-7) return dot(n,c)<0?one(n)*-1.:one(n);
            }
            return one(c);
        }
        if (t>=0 && t<=1) return tangent(k,t,cross_n);
        if (!bez[z]) {
            if (!cross_n || !slice) return T[z];
            P n=cross_n(point(t));
            return norm(n)>1e-7?(dot(n,T[z])<0?one(n)*-1.:one(n)):T[z];
        }
        P d;
        if (t<0) casteljau(head,t/a,&d); else casteljau(tail,(t-b)/(1-b),&d);
        return one(d);
    }
    double speed(double) const { return gem; }
    void make_smooth(double extend) {
        const int N=1024;
        static const double gx[4]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
        static const double gw[4]={.3478548451374538,.6521451548625461,.6521451548625461,.3478548451374538};
        auto piece=[&](double t0,double t1) {
            double s=0;
            for (int j=0;j<4;++j) s+=gw[j]*norm(k.touch((t0+t1)/2+(t1-t0)/2*gx[j]).second);
            return s*(t1-t0)/2;
        };
        std::vector<double> s(N+1,0.);
        for (int i=0;i<N;++i) s[i+1]=s[i]+piece(double(i)/N,double(i+1)/N);
        const double L=s[N];
        require(L>0,"fillet: edge without length");
        gem=L;
        auto t_of=[&](double tau) {
            double target=tau*L;
            int i=int(std::upper_bound(s.begin(),s.end(),target)-s.begin())-1;
            i=std::clamp(i,0,N-1);
            double lo=double(i)/N,hi=double(i+1)/N;
            for (int it=0;it<60 && hi-lo>1e-17;++it) {
                double m=(lo+hi)/2;
                if (s[i]+piece(double(i)/N,m)<target) lo=m; else hi=m;
            }
            return (lo+hi)/2;
        };
        e0=bez[0]?0:std::min(1.,extend/L);
        e1=bez[1]?0:std::min(1.,extend/L);
        for (int z=0;z<2;++z) v[z]=T[z]*L;
        double magnitude=1;
        for (P q:k.p) magnitude=std::max({magnitude,std::abs(q.x),std::abs(q.y),std::abs(q.z)});
        auto F=[&](double u) {
            double tau=-e0+(1+e0+e1)*u;
            P q;
            if (tau<=0) { q=k(0)+v[0]*tau; if (tau<0 && slice) q=slice(q,T[0]); }
            else if (tau>=1) { q=k(1)+v[1]*(tau-1); if (tau>1 && slice) q=slice(q,T[1]); }
            else q=k(t_of(tau));
            return std::vector<double>{q.x,q.y,q.z};
        };
        auto pv=fit_degree(F,[](const std::vector<double>& x,const std::vector<double>& y) {
                              return norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]});
                          },1e-11*magnitude,7,2,512);
        smooth=Curve{};
        smooth.g=pv.g; smooth.k=pv.knots;
        for (auto& w:pv.poles) smooth.p.push_back({w[0],w[1],w[2]});
        smooth.w.assign(smooth.p.size(),1.);
    }
};

// Point on the arc from a to b about c, s = 0 at a and 1 at b.
P arc_point(P c,P a,P b,double s) {
    P u=a-c,v=b-c;
    double r=norm(u);
    double th=dmath::atan2(norm(cross(u,v)),dot(u,v));
    if (th<1e-14) return a;
    P e=one(v-u*(dot(u,v)/dot(u,u)));
    return c+u*dmath::cos(s*th)+e*(r*dmath::sin(s*th));
}
double arc_param(P c,P a,P b,P x) {
    P u=a-c,v=b-c,w=x-c;
    P n=cross(u,v);
    double th=dmath::atan2(norm(n),dot(u,v));
    n=one(n);
    return dmath::atan2(dot(cross(u,w),n),dot(u,w))/th;
}

// Secant method; true if |h| is within tol.
template<class F> bool root(F h,double t,double dt,double& out,double tol) {
    double a=t,fa=h(a),b=t+dt,fb=h(b);
    for (int it=0;it<80;++it) {
        if (!std::isfinite(fa) || !std::isfinite(fb)) return false;
        if (std::abs(fb)<=tol) { out=b; return true; }
        if (fb==fa) return false;
        double c=b-fb*(b-a)/(fb-fa);
        a=b; fa=fb; b=c; fb=h(b);
    }
    if (!std::isfinite(fb)) return false;
    out=b;
    return std::abs(fb)<=tol;
}

// Smooth step from 0 to 1 with the first seven derivatives zero at both ends (C7, so also C2): s^8 sum_k C(7+k,k)
// C(15,7-k) (-s)^k. This keeps the rolling-ball face smooth enough across the zone bound for one B-spline patch of
// degree 7 without a kink (a C0 seam in the patch breaks the trim quadrature).
double step(double s) {
    s=std::clamp(s,0.,1.);
    static const double c[8]={6435,-40040,108108,-163800,150150,-83160,25740,-3432};
    double p=0;
    for (int k=7;k>=0;--k) p=p*s+c[k];
    double s8=s*s*s*s; s8*=s8;
    return s8*p;
}

struct Blend {
    int edge=0,L=-1,R=-1;
    double sigma=1,r=0,scale=1;
    // Setback: at end z the radius goes smoothly over [zone[z][0], zone[z][1]] (in t) from r to angle[z], the radius
    // of the ball corner; zone[z][1] lies in the transverse plane of the corner center.
    double angle[2]={0,0},zone[2][2]={{0,0},{0,0}};
    // Variation: the radius linear along a straight edge, w0 at wa and w1 at wb (sections perpendicular to the edge
    // stay circular arcs of that radius).
    bool law=false;
    double w0=0,w1=0;
    P wa,wb;
    bool variable() const { return law || angle[0]>0 || angle[1]>0; }
    double radius(double t) const {
        double x=r;
        if (law) x=w0+(w1-w0)*dot(g->point(t)-wa,wb-wa)/dot(wb-wa,wb-wa);
        if (angle[0]>0) x+=(angle[0]-r)*step((zone[0][0]-t)/(zone[0][0]-zone[0][1]));
        if (angle[1]>0) x+=(angle[1]-r)*step((t-zone[1][0])/(zone[1][1]-zone[1][0]));
        return x;
    }
    const Face* A=nullptr;
    const Face* B=nullptr;
    // Vanishing face: the faces of the edge itself, if the ball rolls on the next face (otherwise empty).
    const Face* A0=nullptr;
    const Face* B0=nullptr;
    std::shared_ptr<Guide> g;
    std::vector<std::pair<double,P>> warm; // ascending in t
    double T[2]={0,1};                    // spine at vertex a (0) and b (1)
    double tz[2][2]={{0,0},{1,1}};        // [end][side: 0 L, 1 R] end of the contact curve
    P pz[2][2];
    double Ta=0,Tb=1;                     // range of the rolling-ball face
    Surface face;
    bool sense=true;
    Curve k[2];
    bool zero[2]={false,false};

    P start(double t) const {
        P p=g->point(t);
        if (A0 || B0) {
            // Starting from the ball against the faces of the edge itself (its contact falls outside the consumed
            // face).
            const Face& a0=A0?*A0:*A;
            const Face& b0=B0?*B0:*B;
            P nA=exterior(a0,p,p).n,nB=exterior(b0,p,p).n;
            const P c0=p+(nA+nB)*(sigma*radius(t)/(1+dot(nA,nB)));
            P c=c0;
            return roll(a0,b0,radius(t),sigma,p,g->touch(t),c,scale)?c:c0;
        }
        P nA=exterior(*A,p,p).n,nB=exterior(*B,p,p).n;
        return p+(nA+nB)*(sigma*radius(t)/(1+dot(nA,nB)));
    }
    bool mid(double t,P& c) const {
        P e=g->point(t),T=g->touch(t);
        if (direct) { c=e; return true; }
        if (!warm.empty()) {
            auto it=std::lower_bound(warm.begin(),warm.end(),t,[](const std::pair<double,P>& x,double y) { return x.first<y; });
            if (it==warm.end()) --it;
            else if (it!=warm.begin() && t-std::prev(it)->first<it->first-t) --it;
            c=it->second;
            if (roll(*A,*B,radius(t),sigma,e,T,c,scale)) return true;
        }
        c=start(t);
        return roll(*A,*B,radius(t),sigma,e,T,c,scale);
    }
    P mid(double t) const {
        P c;
        if (!mid(t,c)) {
            if (environment_set("WKERN_ROUND_TRACE")) {
                P e=g->point(t),x=start(t);
                auto fa=exterior(*A,x,e),fb=exterior(*B,x,e);
                std::fprintf(stderr,"no ball: edge %d t %.9g guide (%g,%g,%g) start (%g,%g,%g) foot L (%g,%g,%g) R (%g,%g,%g)\n",edge,t,e.x,e.y,e.z,x.x,x.y,x.z,
                             fa.q.x,fa.q.y,fa.q.z,fb.q.x,fb.q.y,fb.q.z);
            }
            throw Unsupported("fillet: no ball that touches both faces");
        }
        return c;
    }
    void row(double t,P& c,P& qL,P& qR) const {
        c=mid(t);
        if (direct) { contacts(t,qL,qR); return; }
        P e=g->point(t);
        qL=exterior(*A,c,e).q;
        qR=exterior(*B,c,e).q;
    }
    // Section in the transverse plane at t, s = 0 at the contact point on A and 1 on B: the arc of the ball, or for a
    // chamfer (chord) the segment between both contact points. Both lie in the plane perpendicular to the spine
    // through the center (the characteristic circle of a tube surface lies in that normal plane).
    bool chord=false;
    // Chamfer with a distance per side face (rolling_ball.h, Setback): no ball. The contact on a side face lies in the plane
    // perpendicular to the edge, at the straight distance d[side] from it; with an angle (degrees > 0) the contact on the
    // other face is where the line from the contact on face ref, at that angle to the face, meets it. The point of the edge
    // takes the place of the centre of the ball.
    bool direct=false;
    double d[2]={0,0},degrees=0;
    int ref=0;
    const Face& side(int s) const { return s?*B:*A; }
    // The direction into side face s in the plane perpendicular to T at the point e of the edge.
    P inward(int s,P e,P T) const { return s?cross(T,exterior(*B,e,e).n):cross(exterior(*A,e,e).n,T); }
    P at_distance(int s,P e,P T) const {
        const Face& F=side(s);
        const P n=exterior(F,e,e).n,w=one(inward(s,e,T));
        if (F.d.kind==Surface::plane) return e+w*d[s];
        // e + d (w cos x + n sin x) on the face: x = 0 when the face is straight across the edge.
        auto on=[&](double x) { return e+(w*dmath::cos(x)+n*dmath::sin(x))*d[s]; };
        auto h=[&](double x) { return distance_until(F,on(x)); };
        if (std::abs(h(0))<=1e-15*scale) return on(0);
        double x=0;
        if (!root(h,0,1e-6,x,1e-13*scale) || std::abs(x)>1.2)
            throw Unsupported("chamfer: no point of the side face at the given distance from the edge");
        return on(x);
    }
    P at_angle(P q,P e,P T) const {
        const Face &F=side(ref),&G=side(1-ref);
        const P n=exterior(F,q,q).n;
        P back=ref?cross(n,T):cross(T,n); // from the contact towards the edge
        back=one(back);
        const double x=degrees*pi/180;
        const P r=back*dmath::cos(x)+n*(sigma*dmath::sin(x));
        const auto g=exterior(G,e,e);
        const double nr=dot(g.n,r);
        if (!(std::abs(nr)>1e-9)) throw Unsupported("chamfer: the line at the given angle does not meet the other face");
        double l=dot(g.q-q,g.n)/nr;
        if (G.d.kind!=Surface::plane) {
            auto h=[&](double y) { return distance_until(G,q+r*y); };
            if (!(std::abs(h(l))<=1e-15*scale) && !root(h,l,1e-6*std::max(1e-9*scale,std::abs(l)),l,1e-13*scale))
                throw Unsupported("chamfer: the line at the given angle does not meet the other face");
        }
        if (!(l>0)) throw Unsupported("chamfer: the line at the given angle does not meet the other face");
        return q+r*l;
    }
    void contacts(double t,P& qL,P& qR) const {
        const P e=g->point(t),T=g->touch(t);
        P q[2];
        if (degrees>0) { q[ref]=at_distance(ref,e,T); q[1-ref]=at_angle(q[ref],e,T); }
        else for (int s=0;s<2;++s) q[s]=at_distance(s,e,T);
        qL=q[0]; qR=q[1];
    }
    // Outward at a point p of the cross-section at t, seen from the centre of the ball or from the edge.
    P outward(double t,P p) const { const P c=mid(t); return (sigma<0)!=direct?p-c:c-p; }
    P point(double t,double s) const {
        P c,qL,qR;
        row(t,c,qL,qR);
        if (chord) return qL+(qR-qL)*s;
        return arc_point(c,qL,qR,s);
    }
    // Tangent of the spine: perpendicular to both normals at the touch points.
    P touch(double t,P c) const {
        if (direct) return g->touch(t);
        P e=g->point(t);
        P x=cross(exterior(*A,c,e).n,exterior(*B,c,e).n);
        x=one(x);
        return dot(x,g->touch(t))<0?x*-1.:x;
    }
    double width(double t) const { return 3*r/std::max(1e-300,g->speed(t)); }
};

// Transverse plane of the fillet through x: t with (x - c(t)).c'(t) = 0, from t0. d = distance to the ball tube, s =
// place on the arc.
bool project(const Blend& a,P x,double t0,double& t,double& s,double& d) {
    bool ok=true;
    auto h=[&](double tt) {
        P c;
        if (!a.mid(tt,c)) { ok=false; return none; }
        return dot(x-c,a.touch(tt,c));
    };
    double out;
    if (!root(h,t0,1e-7*(1+std::abs(t0)),out,1e-12*a.scale) || !ok) return false;
    t=out;
    P c,qL,qR;
    a.row(t,c,qL,qR);
    if (a.chord) {
        // Distance to the chord in the transverse plane, positive away from the center (as outside the ball tube).
        const P u=qR-qL;
        const double uu=dot(u,u);
        if (!(uu>0)) return false;
        const P w=qL-c,n=w-u*(dot(w,u)/uu);
        if (!(norm(n)>0)) return false;
        s=dot(x-qL,u)/uu;
        d=dot(x-qL,one(n))*(a.direct?-1:1);
        return true;
    }
    d=norm(x-c)-a.r;
    s=arc_param(c,qL,qR,x);
    return true;
}

// An intersection line as a function of p in [0, pmax]: per p a root t of h(p, t).
struct Trace {
    std::function<double(double,double)> h;
    std::function<bool(double)> valid; // after the last h evaluation
    std::map<double,double> t;
    double tol=1e-12,dt=1e-7;
    double guess(double p) const { return estimate(t,p); }
    static double estimate(const std::map<double,double>& t,double p) {
        auto it=t.lower_bound(p);
        if (it==t.end()) {
            auto b=std::prev(it);
            if (b==t.begin()) return b->second;
            auto a=std::prev(b);
            return b->second+(b->second-a->second)*(p-b->first)/(b->first-a->first);
        }
        if (it->first==p || it==t.begin()) return it->second;
        auto a=std::prev(it);
        return a->second+(it->second-a->second)*(p-a->first)/(it->first-a->first);
    }
    bool loose(double p,double& out) {
        double g0=guess(p);
        if (root([&](double x) { return h(p,x); },g0,dt,out,tol) && valid(p)) { t[p]=out; return true; }
        return false;
    }
    double at(double p) {
        double u;
        if (!loose(p,u)) {
            if (environment_set("WKERN_ROUND_TRACE")) {
                double g0=guess(p);
                std::fprintf(stderr,"trace: p %.17g guess %.17g h(guess) %g valid %d tol %g\n",p,g0,h(p,g0),int(valid(p)),tol);
                double a=g0,fa=h(p,a),b=g0+dt,fb=h(p,b);
                for (int it=0;it<12;++it) {
                    std::fprintf(stderr,"   it %d t %.17g h %.6g valid %d\n",it,b,fb,int(valid(p)));
                    if (fb==fa) break;
                    double c=b-fb*(b-a)/(fb-fa); a=b; fa=fb; b=c; fb=h(p,b);
                }
            }
            throw Unsupported("fillet: intersection line cannot be followed");
        }
        return u;
    }
};
// Find a root of h(p, .) in [lo, hi] that is valid, preferably the closest.
bool search(Trace& sp,double p,double lo,double hi,double preference,double& out) {
    const int M=600;
    double best=none,dist=1e300;
    double tp=lo,fp=sp.h(p,tp);
    bool gp=std::isfinite(fp) && sp.valid(p);
    for (int k=1;k<=M;++k) {
        double tq=lo+(hi-lo)*k/M,fq=sp.h(p,tq);
        bool gq=std::isfinite(fq) && sp.valid(p);
        if (gp && gq && (fp<0)!=(fq<0)) {
            double a=tp,b=tq,fa=fp;
            for (int it=0;it<200 && b-a>1e-15*(1+std::abs(a));++it) {
                double m=(a+b)/2,fm=sp.h(p,m);
                if ((fm<0)==(fa<0)) { a=m; fa=fm; } else b=m;
            }
            double x=(a+b)/2;
            sp.h(p,x);
            if (sp.valid(p) && std::abs(x-preference)<dist) { dist=std::abs(x-preference); best=x; }
        }
        tp=tq; fp=fq; gp=gq;
    }
    if (!std::isfinite(best)) return false;
    double u;
    out=best;
    if (root([&](double x) { return sp.h(p,x); },best,sp.dt,u,sp.tol) && sp.valid(p)) out=u;
    if (!(std::abs(sp.h(p,out))<=sp.tol*1e3 && sp.valid(p))) return false;
    sp.t[p]=out;
    return true;
}

struct Weld { Curve k; int f1,f2; };

// Two curves that join tangentially at an ordinary vertex as one curve: a line or circular arc exactly, otherwise two
// B-splines of the same degree in sequence (C0 knot).
bool add_to(const Curve& a,const Curve& b,double tol,Curve& out) {
    std::vector<P> m;
    for (int i=0;i<=16;++i) m.push_back(a(i/16.));
    for (int i=1;i<=16;++i) m.push_back(b(i/16.));
    Shape v=recognize(m,tol);
    if (v.kind==1) { out=nurbs::line(a.p.front(),b.p.back()); return true; }
    if (v.kind==2 && norm(a.p.front()-b.p.back())>tol) { out=make(v,a.p.front(),b.p.back(),a.p.back()); return true; }
    if (a.g!=b.g) return false;
    double la=0,lb=0;
    for (int i=0;i<16;++i) { la+=norm(a((i+1)/16.)-a(i/16.)); lb+=norm(b((i+1)/16.)-b(i/16.)); }
    const double s=la/(la+lb);
    out=Curve{};
    out.g=a.g;
    // knots: those of a on [0,s] without the last g+1, the seam g times, those of b on [s,1] without the first g+1
    for (std::size_t i=0;i+a.g+1<a.k.size();++i) out.k.push_back(a.k[i]*s);
    for (int i=0;i<a.g;++i) out.k.push_back(s);
    for (std::size_t i=b.g+1;i<b.k.size();++i) out.k.push_back(s+(1-s)*b.k[i]);
    Row wa=a.w.empty()?Row(a.p.size(),1.):a.w,wb=b.w.empty()?Row(b.p.size(),1.):b.w;
    if (std::abs(wa.back()-wb.front())>1e-12) { // make the weights at the seam equal
        double f=wa.back()/wb.front();
        for (double& w:wb) w*=f;
    }
    out.p=a.p; out.w=wa;
    out.p.insert(out.p.end(),b.p.begin()+1,b.p.end());
    out.w.insert(out.w.end(),wb.begin()+1,wb.end());
    return out.k.size()==out.p.size()+out.g+1;
}

} // namespace

// Vertices with exactly two edges between the same two faces that continue tangentially (as the boolean operations
// leave them where another solid touched an edge) are removed: the fillet then sees one edge.
Hull simplify(const Hull& r,double tol,bool closed) {
    const int nr=int(r.edges.size());
    std::vector<int> left(nr,-1),right(nr,-1);
    for (int f=0;f<int(r.faces.size());++f) for (auto& l:r.faces[f].loops) for (int id:l)
        (id>0?left:right)[std::abs(id)-1]=f;
    std::vector<std::vector<int>> at(r.points.size());
    for (int i=0;i<nr;++i) { at[r.edges[i].a].push_back(i); if (r.edges[i].b!=r.edges[i].a) at[r.edges[i].b].push_back(i); }
    std::vector<bool> away(r.points.size(),false);
    for (std::size_t v=0;v<r.points.size();++v) {
        if (at[v].size()!=2) continue;
        int i=at[v][0],j=at[v][1];
        if (r.edges[i].a==r.edges[i].b || r.edges[j].a==r.edges[j].b) continue;
        if (std::set<int>{left[i],right[i]}!=std::set<int>{left[j],right[j]}) continue;
        // Does the chain continue tangentially: the chord directions away from v opposite.
        P ti=chord(r.edges[i].k,r.edges[i].a==int(v)?0:1,1e-4)*(r.edges[i].a==int(v)?1.:-1.);
        P tj=chord(r.edges[j].k,r.edges[j].a==int(v)?0:1,1e-4)*(r.edges[j].a==int(v)?1.:-1.);
        if (dot(one(ti),one(tj))>-1+1e-9) continue;
        away[v]=true;
    }
    if (std::find(away.begin(),away.end(),true)==away.end()) return r;
    // Per face the loops as curves; merge consecutive curves across a removed vertex.
    std::map<std::pair<int,int>,Curve> made; // (start, end) -> merged curve
    auto piece=pieces(r);
    std::vector<Piece> out;
    for (std::size_t f=0;f<r.faces.size();++f) {
        Piece st{piece[f].d,piece[f].sense,{}};
        for (std::size_t li=0;li<r.faces[f].loops.size();++li) {
            auto& ids=r.faces[f].loops[li];
            const int n=int(ids.size());
            auto begin=[&](int k) { int id=ids[k]; auto& e=r.edges[std::abs(id)-1]; return id>0?e.a:e.b; };
            // Start at a vertex that stays.
            int s0=-1;
            for (int k=0;k<n && s0<0;++k) if (!away[begin(k)]) s0=k;
            if (s0<0 && closed) { // the lowest number: the same vertex in the loop on the other side
                s0=0;
                for (int k=1;k<n;++k) if (begin(k)<begin(s0)) s0=k;
            }
            if (s0<0) { st.loops.push_back(piece[f].loops[li]); continue; }
            nurbs::Loop loop;
            for (int k=0;k<n;) {
                int a=(s0+k)%n;
                int pa=begin(a);
                Curve c=piece[f].loops[li][a];
                int m=1;
                while (k+m<n && away[begin((s0+k+m)%n)]) {
                    Curve d;
                    int b=(s0+k+m)%n;
                    if (!add_to(c,piece[f].loops[li][b],tol,d)) break;
                    c=d; ++m;
                }
                int pe=begin((s0+k+m)%n);
                if (m>1) {
                    auto it=made.find({pe,pa});
                    if (it!=made.end()) c=nurbs::times(it->second);
                    else made[{pa,pe}]=c;
                }
                loop.push_back(c);
                k+=m;
            }
            st.loops.push_back(loop);
        }
        out.push_back(st);
    }
    Hull created=sew(out);
    created.deviation=r.deviation;
    return created;
}

namespace {
Curve end_arc(P c,P p,P q,double tol,bool& zero) {
    zero=norm(p-q)<=tol;
    if (zero) return {};
    P n=cross(p-c,q-c);
    require(norm(n)>tol*tol,"fillet: end arc undetermined");
    return arc(c,one(n),p,q);
}
}

namespace {
// Parameters (u, v) of the foot point of q on a B-spline patch: Newton from (u, v) (warm), or first the closest point
// of a grid if cold; within [0, 1].
void patch_uv(const Patch& patch,P q,double& bu,double& bv,bool cold) {
    if (cold) {
        double best=1e300;
        for (int i=0;i<=32;++i) for (int j=0;j<=32;++j) {
            const double s=norm(patch(i/32.,j/32.).p-q);
            if (s<best) { best=s; bu=i/32.; bv=j/32.; }
        }
    }
    for (int i=0;i<60;++i) {
        auto jt=patch(bu,bv);
        const P m=cross(jt.du,jt.dv);
        const double mm=dot(m,m);
        if (!(mm>1e-30)) return;
        const P e=q-jt.p;
        const double t_now=std::clamp(bu+dot(cross(e,jt.dv),m)/mm,0.,1.),nv=std::clamp(bv+dot(cross(jt.du,e),m)/mm,0.,1.);
        const bool done=std::abs(t_now-bu)+std::abs(nv-bv)<1e-15;
        bu=t_now; bv=nv;
        if (done) break;
    }
}

// Where a contact curve crosses a knot line of its B-spline surface the rolling-ball face is only finitely smooth (the
// surface is C1 or C2 there), so a break for the fit. contact(u) gives the contact point at parameter u in [0, 1] of
// the rolling-ball face.
std::vector<double> node_crossings(const Patch& patch,const std::function<P(double)>& contact) {
    std::vector<double> out;
    for (int direction=0;direction<2;++direction) {
        std::vector<double> node;
        for (double k:direction?patch.kv:patch.ku)
            if (k>1e-12 && k<1-1e-12 && (node.empty() || k!=node.back())) node.push_back(k);
        if (node.empty()) continue;
        double pu=.5,pv=.5;
        auto par=[&](double u,double& su,double& sv) { patch_uv(patch,contact(u),su,sv,false); return direction?sv:su; };
        patch_uv(patch,contact(0),pu,pv,true);
        double previous=direction?pv:pu;
        const int n=96;
        for (int k=1;k<=n;++k) {
            const double u1=double(k)/n;
            double su=pu,sv=pv;
            const double w1=par(u1,su,sv);
            for (double kn:node) if ((previous-kn)*(w1-kn)<0) {
                double lo=double(k-1)/n,hi=u1,flo=previous-kn,bu=pu,bv=pv;
                for (int it=0;it<50;++it) {
                    const double m=(lo+hi)/2;
                    double mu=bu,mv=bv;
                    const double fm=par(m,mu,mv)-kn;
                    if ((fm<0)==(flo<0)) { lo=m; flo=fm; bu=mu; bv=mv; } else hi=m;
                }
                out.push_back((lo+hi)/2);
            }
            previous=w1; pu=su; pv=sv;
        }
    }
    return out;
}

// Fillet (chamfer = false) or chamfer: a chamfer is the chord of the rolling ball between its contact points (plane,
// cone or ruled B-spline face), with the radius for which the contact points lie at the requested distance from the
// edge. Split edges at the given points (each on the closest edge): a new vertex, the edge in two pieces, both loops
// updated.
Hull split(Hull r,const std::vector<P>& points) {
    for (P q:points) {
        int best=-1;
        double d=1e300,tb=0;
        for (int i=0;i<int(r.edges.size());++i) {
            double t=closest(r.edges[i].k,q),a=norm(r.edges[i].k(t)-q);
            if (a<d) { d=a; best=i; tb=t; }
        }
        require(best>=0 && d<=1e-7*std::max(1.,r.size()) && tb>1e-9 && tb<1-1e-9,"fillet: setback point not on an edge");
        HullEdge e=r.edges[best];
        int np=int(r.points.size()),nj=int(r.edges.size());
        r.points.push_back(q);
        Curve k1=subcurve(e.k,0,tb),k2=subcurve(e.k,tb,1);
        k1.p.back()=q; k2.p.front()=q;
        r.edges[best]={e.a,np,k1};
        r.edges.push_back({np,e.b,k2});
        for (auto& f:r.faces) for (auto& l:f.loops) {
            std::vector<int> created;
            for (int id:l) {
                if (id==best+1) { created.push_back(best+1); created.push_back(nj+1); }
                else if (id==-(best+1)) { created.push_back(-(nj+1)); created.push_back(-(best+1)); }
                else created.push_back(id);
            }
            l=created;
        }
    }
    return r;
}

// Plan for a chain along a vanishing face, after splitting its edges: per piece (a point on it) the face M that
// vanishes and the next face F on which the ball rolls, and the centers of the balls where the chain passes from one
// next face to the other.
struct Plan {
    struct Part { P point; int M=-1,F=-1; };
    std::vector<Part> parts;
    std::vector<P> spheres;
    bool partly=false;   // M vanishes only over part of the edge (F == M: the piece simply rolls on M)
};


// Choice by bounding box where no single edge has that box: the edge lies in the hull in pieces (a circle split on
// writing or by a boolean). Then the chains of edges inside the box that join tangentially at their shared vertices
// and together fill exactly that box. Returns the number of chosen edges.
int split_parts(const Hull& r,EdgeBoxes& boxes,const std::vector<std::vector<int>>& at,const Choice& k,double t,
              std::vector<bool>& chosen,std::vector<double>& radius_of,double radius) {
    const int nr=int(r.edges.size());
    std::vector<char> inner(nr,0);
    for (int i=0;i<nr;++i) {
        if (r.edges[i].a==r.edges[i].b) continue; // closed edge: its box is the whole curve
        inner[i]=boxes.within(i,k.low,k.high,t);
        if (inner[i] && environment_set("WKERN_ROUND_TRACE")) {
            const Box& d=boxes.of(i);
            std::fprintf(stderr,"choice: edge %d %d-%d inside, box (%g,%g,%g)-(%g,%g,%g)\n",i,r.edges[i].a,r.edges[i].b,d.lo.x,d.lo.y,d.lo.z,d.hi.x,d.hi.y,d.hi.z);
        }
    }
    auto direction=[&](int i,int v) { // unit direction away from vertex v
        const auto& e=r.edges[i];
        return e.a==v?one(chord(e.k,0)):one(chord(e.k,1))*-1.;
    };
    std::vector<char> seen(nr,0);
    int n=0;
    for (int i=0;i<nr;++i) if (inner[i] && !seen[i]) {
        std::vector<int> row{i};
        seen[i]=1;
        for (std::size_t q=0;q<row.size();++q) {
            const int j=row[q];
            for (int v:{r.edges[j].a,r.edges[j].b}) for (int m:at[v])
                if (inner[m] && !seen[m] && dot(direction(j,v),direction(m,v))<-1+1e-4) { seen[m]=1; row.push_back(m); }
        }
        if (row.size()<2) continue;
        Box d;
        for (int j:row) d.take(boxes.of(j));
        if (norm(d.lo-k.low)<=t && norm(d.hi-k.high)<=t)
            for (int j:row) { chosen[j]=true; radius_of[j]=radius; ++n; }
    }
    return n;
}

// Chamfers with own distances that end in vertex v: on every side face two of them share, they end where their contact curves
// on that face meet (in a tangent chain in the vertex itself). Newton on the parameters of both curves.
void meet_contacts(const Hull& r,int v,const std::vector<int>& edges,std::map<int,Blend>& blends) {
    for (std::size_t i=0;i<edges.size();++i) for (std::size_t j=i+1;j<edges.size();++j) {
        auto &a=blends.at(edges[i]),&b=blends.at(edges[j]);
        const int za=r.edges[a.edge].a==v?0:1,zb=r.edges[b.edge].a==v?0:1;
        for (int sa=0;sa<2;++sa) for (int sb=0;sb<2;++sb) {
            if ((sa?a.R:a.L)!=(sb?b.R:b.L)) continue;
            auto on=[](const Blend& x,int s,double t) { P q[2]; x.contacts(t,q[0],q[1]); return q[s]; };
            double ta=za,tb=zb;
            P qa=on(a,sa,ta),qb=on(b,sb,tb);
            const double step=1e-6;
            for (int it=0;it<40 && norm(qa-qb)>1e-15*a.scale;++it) {
                const P da=(on(a,sa,ta+step)-on(a,sa,ta-step))/(2*step),db=(on(b,sb,tb+step)-on(b,sb,tb-step))/(2*step),w=qb-qa;
                const double aa=dot(da,da),bb=dot(db,db),ab=dot(da,db),det=aa*bb-ab*ab;
                if (!(det>1e-14*aa*bb)) break;
                const double xa=(dot(w,da)*bb-dot(w,db)*ab)/det,xb=(dot(w,da)*ab-dot(w,db)*aa)/det;
                ta+=xa; tb+=xb;
                qa=on(a,sa,ta); qb=on(b,sb,tb);
                if (std::abs(xa)+std::abs(xb)<1e-16) break;
            }
            if (!(norm(qa-qb)<=1e-9*a.scale))
                throw Unsupported("chamfer: the contact curves of two chamfers with own distances do not meet at their common vertex");
            a.tz[za][sa]=ta; b.tz[zb][sb]=tb;
            a.pz[za][sa]=b.pz[zb][sb]=qa;
        }
    }
}

Hull edit(const Hull& r0,const std::vector<Choice>& choices,double size_in,bool chamfer,bool first=true,const Plan* plan=nullptr,
            const std::vector<std::pair<P,double>>* course=nullptr,bool open=true) {
    require(size_in>0,chamfer?"chamfer: distance must be positive":"fillet: radius must be positive");
    double radius=size_in;
    const double size=r0.size(),tol=1e-9*std::max(1.,size),bound=1e-11*std::max(1.,size);
    const Hull r=first?simplify(r0,tol):r0;
    const bool trace=environment_set("WKERN_ROUND_TRACE");
    const int nr=int(r.edges.size()),nf=int(r.faces.size());
    double deviation=r.deviation;
    std::vector<int> left(nr,-1),right(nr,-1);
    for (int f=0;f<nf;++f) for (auto& l:r.faces[f].loops) for (int id:l)
        (id>0?left:right)[std::abs(id)-1]=f;
    for (int i=0;i<nr;++i) require(left[i]>=0 && right[i]>=0,"fillet: open hull");
    std::vector<std::vector<int>> at(r.points.size());
    for (int i=0;i<nr;++i) { at[r.edges[i].a].push_back(i); if (r.edges[i].b!=r.edges[i].a) at[r.edges[i].b].push_back(i); }

    auto normal=[&](int f,P p) { return exterior(r.faces[f],p,p).n; };
    // nL x nR of edge i, for its tangent.
    auto cross_of=[&](int i) {
        int L=left[i],R=right[i];
        return std::function<P(P)>([&r,L,R](P p) {
            return cross(exterior(r.faces[L],p,p).n,exterior(r.faces[R],p,p).n);
        });
    };
    auto direction=[&](int i,double t) { return tangent(r.edges[i].k,t,cross_of(i)); };
    auto smooth=[&](int i) {
        P p=r.edges[i].k(.5);
        return norm(cross(normal(left[i],p),normal(right[i],p)))<1e-9;
    };
    std::vector<bool> chosen(nr,false);
    std::vector<double> radius_of(nr,size_in);
    // Chamfer with own distances per edge: d[0] on the face left of the edge, d[1] on the face right of it.
    const bool direct=chamfer && std::any_of(choices.begin(),choices.end(),[](const Choice& k) { return k.setback.has_value(); });
    struct Sides { double d[2]={0,0},degrees=0; int ref=0; Sides swapped() const { return {{d[1],d[0]},degrees,1-ref}; } };
    std::vector<Sides> sides(nr);
    auto same_sides=[](const Sides& a,const Sides& b) {
        return a.degrees==b.degrees && (a.degrees>0?a.ref==b.ref && a.d[a.ref]==b.d[b.ref]:a.d[0]==b.d[0] && a.d[1]==b.d[1]);
    };
    EdgeBoxes boxes(r);
    for (auto& k:choices) {
        require(!(chamfer && k.radius>0),"chamfer: one distance for all edges");
        require(!direct || (k.point && k.setback),"chamfer: every edge needs its own distances");
        int n=0;
        double t=std::max(1e-6,1e-7*size);
        if (k.point) {
            // The edge through the point: the closest one, within 1e-6 of the size.
            int best=-1;
            double d=1e300;
            for (int i=0;i<nr;++i) {
                auto& e=r.edges[i];
                double a=norm(e.k(closest(e.k,k.low))-k.low);
                if (a<d) { d=a; best=i; }
            }
            if (!(best>=0 && d<=1e-6*std::max(1.,size)))
                throw Unsupported("fillet: no edge through the point ("+number(k.low.x)+", "+number(k.low.y)+", "+
                                      number(k.low.z)+"), closest at "+number(d));
            if (direct) {
                const auto& b=*k.setback;
                require(b.degrees>0?b.left>0!=b.right>0:b.left>0 && b.right>0,"chamfer: the distances must be positive");
                Sides s{{b.left,b.right},b.degrees,b.left>0?0:1};
                if (dot(direction(best,closest(r.edges[best].k,k.low)),b.along)<0) s=s.swapped();
                require(!chosen[best] || same_sides(sides[best],s),"chamfer: one edge with two different distances");
                sides[best]=s;
            }
            chosen[best]=true;
            radius_of[best]=k.radius>0?k.radius:size_in;
            continue;
        }
        for (int i=0;i<nr;++i) if (boxes.same(i,k.low,k.high,t)) { chosen[i]=true; radius_of[i]=k.radius>0?k.radius:size_in; ++n; }
        if (n==0) n=split_parts(r,boxes,at,k,t,chosen,radius_of,k.radius>0?k.radius:size_in);
        require(n>0,"fillet: no edge in the choice");
    }
    auto touch=[&](int i,int v,int z) { // tangent vector away from vertex v, end z
        auto& e=r.edges[i];
        (void)v; (void)e;
        return z==0?direction(i,0):direction(i,1)*-1.;
    };
    auto ending=[&](int i,int v) { return r.edges[i].a==v?0:1; };
    for (bool further=true;further;) {
        further=false;
        for (int i=0;i<nr;++i) if (chosen[i]) for (int z=0;z<2;++z) {
            int v=z?r.edges[i].b:r.edges[i].a;
            P t=touch(i,v,z);
            for (int j:at[v]) if (!chosen[j] && j!=i && !smooth(j)) for (int y=0;y<2;++y) {
                if ((y?r.edges[j].b:r.edges[j].a)!=v) continue;
                if (!(dot(touch(j,v,y),t)<-1+1e-9)) {
                    if (trace && dot(touch(j,v,y),t)<-.99)
                        std::fprintf(stderr,"chain %d -> %d not: tangents 1 + cos %g at (%g,%g,%g)\n",i,j,1+dot(touch(j,v,y),t),
                                     r.points[v].x,r.points[v].y,r.points[v].z);
                    continue;
                }
                // Only a real continuation: at v the same two face normals (the fillet runs on smoothly), not an edge
                // that happens to lie in the extension.
                P p=r.points[v];
                P a1=normal(left[i],p),b1=normal(right[i],p),a2=normal(left[j],p),b2=normal(right[j],p);
                // Equal to 1e-7, or to 1e-5 of the angle between both faces (a touch point between two approximated
                // surfaces: a sharp edge tolerates more difference than an almost smooth one).
                const double bound=std::max(1e-7,1e-5*norm(a1-b1));
                bool same=(norm(a1-a2)<bound && norm(b1-b2)<bound) || (norm(a1-b2)<bound && norm(b1-a2)<bound);
                // And the same kind of edge: a concave edge does not continue into a convex one (the miter edge of two
                // convex fillets below a concave corner has the same normals).
                const P di=t*(z==0?1.:-1.),dj=touch(j,v,y)*(y==0?1.:-1.);
                const double ci=dot(cross(a1,b1),di),cj=dot(cross(a2,b2),dj);
                if (trace) std::fprintf(stderr,"chain %d -> %d at (%g,%g,%g): normals %g %g, sense %g\n",i,j,p.x,p.y,p.z,
                                        std::min(norm(a1-a2),norm(a1-b2)),std::min(norm(b1-b2),norm(b1-a2)),ci*cj);
                if (same && ci*cj>0) {
                    chosen[j]=true; radius_of[j]=radius_of[i]; further=true;
                    sides[j]=norm(a1-a2)<bound && norm(b1-b2)<bound?sides[i]:sides[i].swapped();
                }
            }
        }
    }
    for (int i=0;i<nr;++i) if (chosen[i]) require(!smooth(i),"fillet: chosen edge between tangent faces");
    // All edges of a convex polyhedron with one radius: the opening (blend/rolling_ball_opening.cpp) where the rolling
    // ball per edge does not give the same faces (vanishing faces, new edges, corners with more than three faces). If
    // the opening cannot be built (shrunk polyhedron empty, flat, or a tangency the input does not decide), then the
    // rolling ball; if that refuses, with the reason of the opening.
    if (open && first && !plan && !course && !chamfer && std::find(chosen.begin(),chosen.end(),false)==chosen.end()) {
        bool one_radius=true;
        for (auto& k:choices) one_radius=one_radius && !(k.radius>0 && k.radius!=size_in);
        std::string reason;
        if (one_radius) {
            if (auto o=opening(r,size_in,reason)) {
                if (trace) std::fprintf(stderr,"opening: %zu faces, %zu edges, %zu vertices\n",o->faces.size(),o->edges.size(),o->points.size());
                return *o;
            }
            if (trace && !reason.empty()) std::fprintf(stderr,"opening: %s\n",reason.c_str());
            if (!reason.empty()) {
                try { return edit(r0,choices,size_in,chamfer,first,plan,course,false); }
                catch (const Unsupported&) { throw Unsupported(reason); }
            }
        }
    }
    if (chamfer && !direct) {
        // Angle psi between the outward normals; the ball lies in the wedge of pi - psi, its contact points at r /
        // tan((pi - psi) / 2) from the edge. So one distance requires the same angle everywhere.
        double psi=-1;
        for (int i=0;i<nr;++i) if (chosen[i]) for (double t:{.125,.5,.875}) {
            P p=r.edges[i].k(t);
            double h=dmath::acos(std::clamp(dot(normal(left[i],p),normal(right[i],p)),-1.,1.));
            if (psi<0) psi=h;
            else if (std::abs(h-psi)>1e-9) throw Unsupported("chamfer: angle between the faces not equal everywhere");
        }
        radius=size_in*dmath::tan((pi-psi)/2);
    }

    // Variation: a radius per vertex of the chosen edges; a point inside an edge (a kink in the variation) splits that
    // edge first. Equal radii at both ends: a fixed radius; otherwise linear along a straight edge.
    std::map<int,std::pair<double,double>> law_of;
    if (course && !chamfer) {
        const double pt=1e-6*std::max(1.,size);
        std::map<int,double> in_point;
        std::vector<P> inner;
        for (auto& [p,rr]:*course) {
            require(rr>0,"fillet: variation with a radius that is not positive");
            int best_val=-1;
            double d=1e300,bt=0;
            for (int i=0;i<nr;++i) if (chosen[i]) {
                double t=closest(r.edges[i].k,p),a=norm(r.edges[i].k(t)-p);
                if (a<d) { d=a; best_val=i; bt=t; }
            }
            require(best_val>=0 && d<=pt,"fillet: variation point not on a chosen edge");
            const auto& e=r.edges[best_val];
            int v=norm(r.points[e.a]-p)<=pt?e.a:norm(r.points[e.b]-p)<=pt?e.b:-1;
            if (v<0) { inner.push_back(e.k(bt)); continue; }
            auto it=in_point.find(v);
            require(it==in_point.end() || std::abs(it->second-rr)<=1e-12*rr,"fillet: two radii at one corner of the variation");
            in_point[v]=rr;
        }
        if (!inner.empty()) {
            require(first,"fillet: variation point still inside an edge after splitting");
            std::vector<Choice> k2;
            for (int i=0;i<nr;++i) if (chosen[i]) {
                const auto& e=r.edges[i];
                double t=.5;
                for (double cand:{.5,.37,.63,.21,.79}) {
                    bool freeform=true;
                    for (P q:inner) freeform=freeform && norm(e.k(cand)-q)>1e-3*std::max(1.,size);
                    if (freeform) { t=cand; break; }
                }
                P q=e.k(t);
                k2.push_back({q,q,true,0.});
            }
            return edit(split(r,inner),k2,size_in,false,false,plan,course);
        }
        for (int i=0;i<nr;++i) if (chosen[i]) {
            const auto& e=r.edges[i];
            auto a=in_point.find(e.a),b=in_point.find(e.b);
            require(a!=in_point.end() && b!=in_point.end(),"fillet: variation without a radius at an end point of a chosen edge");
            radius_of[i]=std::max(a->second,b->second);
            if (std::abs(a->second-b->second)<=1e-12*radius_of[i]) continue;
            const P A=r.points[e.a],B=r.points[e.b];
            bool straight=norm(B-A)>pt;
            for (double t:{.25,.5,.75}) straight=straight && norm(cross(e.k(t)-A,one(B-A)))<=1e-9*std::max(1.,size);
            require(straight,"fillet: variation with unequal radii only along a straight edge");
            law_of[i]={a->second,b->second};
        }
    }

    double largest=radius;
    for (int i=0;i<nr;++i) if (chosen[i] && !chamfer) largest=std::max(largest,radius_of[i]);
    std::map<int,Blend> roll_of;
    for (int i=0;i<nr;++i) if (chosen[i]) {
        Blend a;
        a.edge=i; a.L=left[i]; a.R=right[i];
        P p=r.edges[i].k(.5),T=direction(i,.5);
        P nL=normal(a.L,p),nR=normal(a.R,p);
        a.sigma=dot(nR,cross(nL,T))<0?-1:1;
        a.r=chamfer?radius:radius_of[i]; a.scale=std::max(1.,size); a.chord=chamfer;
        if (direct) { a.direct=true; a.d[0]=sides[i].d[0]; a.d[1]=sides[i].d[1]; a.degrees=sides[i].degrees; a.ref=sides[i].ref; }
        if (auto w=law_of.find(i);w!=law_of.end()) {
            a.law=true; a.w0=w->second.first; a.w1=w->second.second;
            a.wa=r.points[r.edges[i].a]; a.wb=r.points[r.edges[i].b];
        }
        a.A=&r.faces[a.L]; a.B=&r.faces[a.R];
        const Face* fL=&r.faces[a.L];
        const Face* fR=&r.faces[a.R];
        const double sch=a.scale;
        // Axes for an axis guide: of the surfaces of revolution of both faces.
        std::vector<std::pair<P,P>> axes;
        for (const Face* f:{fL,fR})
            if (f->d.kind==Surface::cylinder || f->d.kind==Surface::cone || f->d.kind==Surface::torus) axes.push_back({f->d.o,f->d.z});
        a.g=std::make_shared<Guide>(r.edges[i].k,cross_of(i),[fL,fR,sch](P x,P T) {
            P c=x;
            return roll(*fL,*fR,0,1,x,T,c,sch)?c:x;
        },4*largest,[fL,fR,sch](P e,P T,P& c) { return roll(*fL,*fR,0,1,e,T,c,sch); },axes);
        if (direct) {
            P qL,qR;
            a.contacts(.5,qL,qR);
            a.r=std::max(norm(qL-p),norm(qR-p));
        }
        roll_of[i]=a;
    }
    // Chamfering at equal distance measures the distance along each side face, across the edge. The chord of the
    // rolling ball puts the contact points at that distance as long as each side face is straight across the edge
    // (plane, or a cylinder or cone along a parallel circle): then the segment from the edge to the contact point lies
    // in the face and has that length. If a side face is curved there (a cylinder along its generator, a sphere, torus
    // or patch), the contact falls elsewhere: refuse.
    if (chamfer && !direct) for (auto& [i,a]:roll_of) for (double t:{.25,.5,.75}) {
        P c,qL,qR;
        a.row(t,c,qL,qR);
        const P e=a.g->point(t);
        for (int z=0;z<2;++z) {
            const P q=z?qR:qL;
            const Face& F=z?*a.B:*a.A;
            const P m=(e+q)*.5;
            const double off=std::abs(norm(q-e)-size_in),outer=norm(exterior(F,m,m).q-m);
            if (trace && !(off<=1e-9*a.scale && outer<=1e-9*a.scale))
                std::fprintf(stderr,"chamfer: edge %d t %g side %d (kind %d): distance %g versus %g, middle %g off the face\n",i,t,z,int(F.d.kind),norm(q-e),size_in,outer);
            if (!(off<=1e-9*a.scale && outer<=1e-9*a.scale))
                throw Unsupported("chamfer: side face curved across the edge (the distance along the face is not that of the rolling ball)");
        }
    }

    // Vanishing face. If the contact of the ball on a side face M falls beyond the far side of M, across a smooth seam
    // to the next face F, the ball rolls on over F: the fillet lies between the other side face and F, the edge stays
    // the guide (its transverse planes), and M vanishes. That only holds if all of M is consumed this way (all its
    // edges chosen, or a smooth seam to such an F); otherwise everything stays as it was. Where the contact on F
    // crosses a seam between two next faces, the edge is split first: every piece rolls on one face.
    struct Over { int side=0,M=-1,F=-1; };
    std::map<int,Over> over;
    std::set<int> away,partly_M;
    if (!chamfer) {
        // A smooth seam, also between approximated surfaces (two fillets that run into each other).
        auto soft=[&](int j) {
            const P p=r.edges[j].k(.5);
            return norm(cross(normal(left[j],p),normal(right[j],p)))<1e-6;
        };
        // Distance from q to the boundary of face f, positive inside the face; m = the closest edge.
        auto side=[&](int f,P q,int& m)->double {
            double best=1e300,out=0;
            m=-1;
            for (auto& l:r.faces[f].loops) for (int id:l) {
                const int j=std::abs(id)-1;
                const auto& k=r.edges[j].k;
                const double t=closest(k,q);
                const P x=k(t);
                const double d=norm(x-q);
                if (!(d<best)) continue;
                best=d; m=j;
                P T=chord(k,t);
                if (id<0) T=T*-1.;
                out=dot(q-x,cross(normal(f,x),T))/std::max(1e-300,norm(T));
            }
            return out;
        };
        auto locate=[&](const Blend& a,int s,Over& out)->bool {
            const double t=.5;
            P c=a.start(t);
            const P e=a.g->point(t),T=a.g->touch(t);
            if (!roll(*a.A,*a.B,a.r,a.sigma,e,T,c,a.scale)) return false;
            const int M=s?a.R:a.L,S=s?a.L:a.R;
            int m=-1;
            if (!(side(M,exterior(r.faces[M],c,e).q,m)<-1e-6*a.scale)) return false;
            if (m<0 || m==a.edge || chosen[m] || !soft(m)) return false;
            int F=left[m]==M?right[m]:left[m];
            for (int it=0;it<8;++it) {
                if (F==M || F==S) return false;
                P c2=c;
                if (!roll(r.faces[S],r.faces[F],a.r,a.sigma,e,T,c2,a.scale)) return false;
                int m2=-1;
                if (side(F,exterior(r.faces[F],c2,e).q,m2)>=-1e-7*a.scale) { out.side=s; out.M=M; out.F=F; return true; }
                if (m2<0 || chosen[m2] || !soft(m2)) return false;
                F=left[m2]==F?right[m2]:left[m2];
            }
            return false;
        };
        if (plan) {
            for (auto& [i,a]:roll_of) for (auto& d:plan->parts) {
                const auto& k=r.edges[i].k;
                if (norm(k(closest(k,d.point))-d.point)>1e-7*a.scale || (a.L!=d.M && a.R!=d.M)) continue;
                if (d.F!=d.M) over[i]={a.L==d.M?0:1,d.M,d.F};
                break;
            }
        } else for (auto& [i,a]:roll_of) for (int s=0;s<2;++s) {
            Over o;
            if (locate(a,s,o)) { over[i]=o; break; }
        }
        std::set<int> Ms;
        for (auto& [i,o]:over) Ms.insert(o.M);
        if (first && !plan && !over.empty()) {
            // Along the chain the next face changes where the ball reaches a seam between two next faces: the point of
            // that seam where the ball that touches there also touches the side face of the edge (inside that side
            // face). It need not lie in a transverse plane inside the edge (next to a vertex of the chain it sometimes
            // lies just in the extension of the guide). So an edge with n switches gets n + 1 pieces, each with its
            // next face, and every piece ends in the transverse plane of the switch ball and not at the split point.
            Plan created;
            std::vector<P> clip;
            std::vector<Choice> k2;
            bool good=true;
            std::map<int,std::set<int>> seams_of;
            for (int M:Ms) {
                std::set<int> own;
                for (auto& l:r.faces[M].loops) for (int id:l) own.insert(std::abs(id)-1);
                auto& seams=seams_of[M];
                for (int m:own) if (!chosen[m]) for (int v:{r.edges[m].a,r.edges[m].b})
                    for (int j:at[v]) if (!own.count(j) && !chosen[j] && soft(j)) seams.insert(j);
            }
            for (auto& [i,a]:roll_of) {
                const auto& ek=r.edges[i].k;
                int M=-1;
                for (int m:Ms) if (a.L==m || a.R==m) M=m;
                if (over.count(i)) M=over[i].M;
                if (M<0) { const P q=ek(.5); k2.push_back({q,q,true,a.r}); continue; }
                const int Si=a.L==M?a.R:a.L;
                const Face& S=r.faces[Si];
                struct Cross { double t; P c; int j; };
                std::vector<Cross> kr;
                for (int j:seams_of[M]) {
                    const auto& nk=r.edges[j].k;
                    auto middle=[&](double s) { const P x=nk(s); return x+normal(left[j],x)*(a.sigma*a.r); };
                    auto g=[&](double s) { return distance_until(S,middle(s))-a.sigma*a.r; };
                    const int N=64;
                    double sp=0,gp=g(0);
                    for (int n=1;n<=N;++n) {
                        const double sq=double(n)/N,gq=g(sq);
                        if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                            double lo=sp,hi=sq,flo=gp;
                            for (int it=0;it<200 && hi-lo>1e-16;++it) {
                                const double mm=(lo+hi)/2,fm=g(mm);
                                if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                            }
                            const P cs=middle((lo+hi)/2);
                            double t;
                            auto f=[&](double x) { return dot(a.g->touch(x),cs-a.g->point(x)); };
                            bool ok=false;
                            try { ok=root(f,closest(ek,cs),1e-6,t,1e-13*a.scale) && t>-.5 && t<1.5; } catch (const Unsupported&) {}
                            if (ok) {
                                const P p=a.g->point(t);
                                int m=-1;
                                const double inner=side(Si,exterior(S,cs,p).q,m);
                                const bool angle=norm(p-ek(0))<=1e-6*a.scale || norm(p-ek(1))<=1e-6*a.scale;
                                if (trace) std::fprintf(stderr,"vanishing face %d: edge %d seam %d t %g point (%g,%g,%g) inside %g corner %d\n",M,i,j,t,p.x,p.y,p.z,inner,int(angle));
                                if (norm(p-cs)<4*a.r && inner>=-1e-7*a.scale && !angle) kr.push_back({t,cs,j});
                            }
                        }
                        sp=sq; gp=gq;
                    }
                }
                std::stable_sort(kr.begin(),kr.end(),[](const Cross& x,const Cross& y) { return x.t<y.t; });
                const int n=int(kr.size());
                if (n==0) {
                    const P q=ek(.5);
                    k2.push_back({q,q,true,a.r});
                    if (over.count(i)) created.parts.push_back({q,M,over[i].F});
                    continue;
                }
                // The next face before and after every switch: on which side of the seam the contact lies just past
                // the switch.
                std::vector<int> forF(n),afterF(n);
                for (int k=0;k<n;++k) {
                    const int j=kr[k].j,Pv=left[j],Qv=right[j];
                    const double t=kr[k].t+1e-3;
                    P c=kr[k].c;
                    const P e=a.g->point(t);
                    if (!roll(S,r.faces[Pv],a.r,a.sigma,e,a.g->touch(t),c,a.scale)) { good=false; break; }
                    const P q=exterior(r.faces[Pv],c,e).q;
                    const auto& nk=r.edges[j].k;
                    const double sj=closest(nk,q);
                    const P x=nk(sj);
                    const bool after=dot(q-x,cross(normal(Pv,x),chord(nk,sj)))>0;
                    afterF[k]=after?Pv:Qv; forF[k]=after?Qv:Pv;
                    if (k>0 && afterF[k-1]!=forF[k]) good=false;
                }
                if (!good) break;
                std::vector<double> sn(n);
                // The split point at the switch, but every piece at least half a radius long (or a fraction of a short
                // edge): the ball of a piece exists only close to its own range.
                const double short_len=.5*a.r/std::max(1e-300,a.g->gem);
                for (int k=0;k<n;++k)
                    sn[k]=std::clamp(kr[k].t,std::min({.75*(k+1)/(n+1),.25*(k+1),(k+1)*short_len}),1-std::min({.75*(n-k)/(n+1),.25*(n-k),(n-k)*short_len}));
                for (int k=0;k<=n;++k) {
                    const double t0=k?sn[k-1]:0,t1=k<n?sn[k]:1;
                    const P q=a.g->point((t0+t1)/2);
                    k2.push_back({q,q,true,a.r});
                    created.parts.push_back({q,M,k<n?forF[k]:afterF[n-1]});
                }
                for (int k=0;k<n;++k) { clip.push_back(a.g->point(sn[k])); created.spheres.push_back(kr[k].c); }
            }
            if (good && !clip.empty()) return edit(split(r,clip),k2,size_in,chamfer,false,&created);
        }
        // Partly vanishing face. The contact on a side face M crosses the far side of M (a smooth seam to F) over a
        // piece of the edge: there M is narrower than the fillet needs. The edge is split where the ball that touches
        // the seam also touches the other side face; in between the ball rolls on F, outside it on M, and the seam
        // ends at both switch points on the contact curve.
        auto partly_plan=[&]()->std::optional<Hull> {
            Plan created;
            created.partly=true;
            std::vector<P> clip;
            std::vector<Choice> k2;
            bool good=true;
            for (auto& [i,a]:roll_of) {
                const auto& ek=r.edges[i].k;
                struct Cross { double t; P c; int j,M; };
                std::vector<Cross> kr;
                for (int s=0;s<2 && good;++s) {
                    const int M=s?a.R:a.L,Si=s?a.L:a.R;
                    const Face& S=r.faces[Si];
                    for (auto& l:r.faces[M].loops) for (int id:l) {
                        const int j=std::abs(id)-1;
                        if (j==i || chosen[j] || !soft(j)) continue;
                        const int F=left[j]==M?right[j]:left[j];
                        if (F==M || F==Si) continue;
                        // A seam in a vertex of the edge belongs to the chain (tangent chain, seam switch).
                        const auto &ei=r.edges[i],&ej=r.edges[j];
                        if (ej.a==ei.a || ej.a==ei.b || ej.b==ei.a || ej.b==ei.b) continue;
                        const auto& nk=r.edges[j].k;
                        auto middle=[&](double x) { const P q=nk(x); return q+normal(M,q)*(a.sigma*a.r); };
                        // Only where the seam lies within reach of the ball along the edge.
                        auto g=[&](double x) {
                            const P q=nk(x);
                            if (norm(ek(closest(ek,q))-q)>4*a.r) return none;
                            return distance_until(S,middle(x))-a.sigma*a.r;
                        };
                        const int N=64;
                        double sp=0,gp=g(0);
                        for (int n=1;n<=N;++n) {
                            const double sq=double(n)/N,gq=g(sq);
                            if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                                double lo=sp,hi=sq,flo=gp;
                                for (int it=0;it<200 && hi-lo>1e-16;++it) {
                                    const double mm=(lo+hi)/2,fm=g(mm);
                                    if (!std::isfinite(fm)) break;
                                    if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                                }
                                const P cs=middle((lo+hi)/2);
                                double t;
                                auto f=[&](double x) { return dot(a.g->touch(x),cs-a.g->point(x)); };
                                bool ok=false;
                                try { ok=root(f,closest(ek,cs),1e-6,t,1e-13*a.scale) && t>1e-6 && t<1-1e-6; } catch (const Unsupported&) {}
                                if (ok) {
                                    const P p=a.g->point(t);
                                    int m=-1;
                                    const double inner=side(Si,exterior(S,cs,p).q,m);
                                    if (trace) std::fprintf(stderr,"partly vanishing face %d: edge %d seam %d t %g point (%g,%g,%g) inside %g\n",M,i,j,t,p.x,p.y,p.z,inner);
                                    if (norm(p-cs)<4*a.r && inner>=-1e-7*a.scale) kr.push_back({t,cs,j,M});
                                }
                            }
                            sp=sq; gp=gq;
                        }
                    }
                }
                std::stable_sort(kr.begin(),kr.end(),[](const Cross& x,const Cross& y) { return x.t<y.t; });
                const int n=int(kr.size());
                if (n==0) { const P q=ek(.5); k2.push_back({q,q,true,a.r}); continue; }
                // One side face per edge; the edge starts and ends on M itself.
                const int M=kr[0].M,Si=a.L==M?a.R:a.L;
                const Face& S=r.faces[Si];
                std::vector<int> forF(n),afterF(n);
                for (int k=0;k<n && good;++k) {
                    if (kr[k].M!=M) { good=false; break; }
                    const int j=kr[k].j,Pv=left[j],Qv=right[j];
                    const double t=kr[k].t+1e-3;
                    P c=kr[k].c;
                    const P e=a.g->point(t);
                    if (!roll(S,r.faces[Pv],a.r,a.sigma,e,a.g->touch(t),c,a.scale)) { good=false; break; }
                    const P q=exterior(r.faces[Pv],c,e).q;
                    const auto& nk=r.edges[j].k;
                    const double sj=closest(nk,q);
                    const P x=nk(sj);
                    const bool after=dot(q-x,cross(normal(Pv,x),chord(nk,sj)))>0;
                    afterF[k]=after?Pv:Qv; forF[k]=after?Qv:Pv;
                    if (k>0 && afterF[k-1]!=forF[k]) good=false;
                }
                if (good && (forF[0]!=M || afterF[n-1]!=M)) good=false;
                if (!good) break;
                std::vector<double> sn(n);
                const double short_len=.5*a.r/std::max(1e-300,a.g->gem);
                for (int k=0;k<n;++k)
                    sn[k]=std::clamp(kr[k].t,std::min({.75*(k+1)/(n+1),.25*(k+1),(k+1)*short_len}),1-std::min({.75*(n-k)/(n+1),.25*(n-k),(n-k)*short_len}));
                for (int k=0;k<=n;++k) {
                    const double t0=k?sn[k-1]:0,t1=k<n?sn[k]:1;
                    const P q=a.g->point((t0+t1)/2);
                    k2.push_back({q,q,true,a.r});
                    created.parts.push_back({q,M,k<n?forF[k]:afterF[n-1]});
                }
                for (int k=0;k<n;++k) { clip.push_back(a.g->point(sn[k])); created.spheres.push_back(kr[k].c); }
            }
            if (good && !clip.empty()) return edit(split(r,clip),k2,size_in,chamfer,false,&created);
            return std::nullopt;
        };
        if (first && !plan && over.empty())
            if (auto out=partly_plan()) return *out;
        // All of M must vanish.
        const bool partly=plan && plan->partly;
        std::map<int,std::set<int>> next;
        for (auto& [i,o]:over) next[o.M].insert(o.F);
        bool whole=true;
        for (int M:Ms) for (auto& l:r.faces[M].loops) for (int id:l) {
            const int j=std::abs(id)-1;
            const int other=left[j]==M?right[j]:left[j];
            const bool good=chosen[j]?(over.count(j) && over[j].M==M):(soft(j) && next[M].count(other));
            if (!good && trace) std::fprintf(stderr,"vanishing face %d: edge %d (chosen %d, to face %d) keeps the face\n",M,j,int(chosen[j]),other);
            whole=whole && good;
        }
        // The middle of an edge lies beyond the seam but the face remains elsewhere: also partly.
        if (!whole && !partly && first && !plan && !over.empty())
            if (auto out=partly_plan()) return *out;
        if (!whole && !partly) over.clear();
        for (auto& [i,o]:over) {
            auto& a=roll_of[i];
            a.A0=a.A; a.B0=a.B;
            if (o.side==0) { a.L=o.F; a.A=&r.faces[o.F]; } else { a.R=o.F; a.B=&r.faces[o.F]; }
            if (partly) partly_M.insert(o.M); else away.insert(o.M);
            if (trace) std::fprintf(stderr,"vanishing face %d: edge %d rolls on face %d (kind %d)\n",o.M,i,o.F,int(r.faces[o.F].d.kind));
        }
    }

    // Corners: 1 tangent chain, 2 ball corner, 3 perpendicular end face, 4 miter, 5 slanted end face, 7 pinched
    // corner.
    struct Angle { int kind=0; P c; std::vector<int> chosen,freeform; int A=-1,B=-1,C=-1,G=-1; double R=0; };
    std::map<int,Angle> angles;
    // Radius of fillet i at vertex v (with a variation that of that end).
    auto radius_at=[&](int i,int v) {
        const auto& a=roll_of.at(i);
        if (!a.law) return a.r;
        return v==r.edges[i].a?a.w0:a.w1;
    };

    // Pinched corner: an edge in a tangent chain along which the ball does not fit (the side face B is more strongly
    // curved there than the ball, such as a corner fillet of smaller radius). The ball rolls along the neighboring
    // edge p until it also touches the side face of the other neighbor q (center c, touch point T on the shared face
    // A) and there continues along q: on A both contact curves pinch together at T. Between T and the contact curve on
    // B (where the offset of B meets the offset plane of A, even if the ball does not fit there) a three-sided face
    // closes: in every half-plane through the normal of A at T the conic that touches A at T and B at its contact
    // point, with the weight of the circular arc over the same angle. Along a cylindrical neighboring fillet that is
    // exactly its planar section. If the corner ball touches B itself (B is a cylinder or torus there with the radius
    // of the ball about an axis through the center, such as the concave transition of a profile of the same radius),
    // the pinch face is a piece of that ball and both neighbors end on their section through the center.
    struct Pinch { int A=-1,B=-1,p=-1,q=-1,vp=-1,vq=-1; double r=0,sigma=1; bool sphere=false; P c,T,nA,P0,Q0; Curve b;
                   bool three=false; int seam[2]={-1,-1}; P footP,footQ,XP,XQ; };
    std::map<int,Pinch> pinch_of;
    if (!chamfer) {
        auto past=[&](const Blend& a) {
            for (double t:{.25,.5,.75}) {
                P c=a.start(t);
                const P e=a.g->point(t),T=a.g->touch(t);
                const double ar=a.radius(t);
                if (!roll(*a.A,*a.B,ar,a.sigma,e,T,c,a.scale)) {
                    if (trace) std::fprintf(stderr,"fits: t %g does not roll\n",t);
                    return false;
                }
                // The ball touches but may not cut the face around its touch point (curvature).
                for (const Face* F:{a.A,a.B}) {
                    const auto u=exterior(*F,c,e);
                    // A real foot point: the center lies on the normal (not clamped to the boundary of a patch).
                    if (norm(cross(c-u.q,u.n))>1e-7*a.scale) {
                        if (trace) std::fprintf(stderr,"fits: t %g no foot point (%g) on face %s (kind %d)\n",t,norm(cross(c-u.q,u.n)),F==a.A?"A":"B",int(F->d.kind));
                        return false;
                    }
                    const P t1=one(cross(u.n,T));
                    for (P d:{t1,t1*-1.,T,T*-1.}) {
                        const P x=exterior(*F,u.q+d*(.05*ar),u.q).q;
                        if (norm(x-c)<ar-1e-9*a.scale) {
                            if (trace) std::fprintf(stderr,"fits: t %g cuts (%g) on face kind %d\n",t,ar-norm(x-c),int(F->d.kind));
                            return false;
                        }
                    }
                }
            }
            return true;
        };
        std::vector<int> tight;
        for (auto& [i,a]:roll_of) if (r.edges[i].a!=r.edges[i].b && !past(a)) tight.push_back(i);
        if (trace) std::fprintf(stderr,"pinch: %zu of %zu edges without a ball\n",tight.size(),roll_of.size());
        for (int i:tight) {
            auto& e=r.edges[i];
            const auto& a=roll_of[i];
            int neighbor[2]={-1,-1};
            bool ok=true;
            for (int z=0;z<2 && ok;++z) {
                const int v=z?e.b:e.a;
                int n=0;
                for (int j:at[v]) if (j!=i && chosen[j]) { neighbor[z]=j; ++n; }
                ok=n==1 && std::find(tight.begin(),tight.end(),neighbor[z])==tight.end() &&
                   dot(touch(i,v,z),touch(neighbor[z],v,ending(neighbor[z],v)))<-1+1e-9;
            }
            if (trace) std::fprintf(stderr,"pinch edge %d: neighbors %d %d ok %d\n",i,neighbor[0],neighbor[1],int(ok));
            if (!ok || neighbor[0]==neighbor[1]) continue;
            const auto& p=roll_of[neighbor[0]];
            const auto& q=roll_of[neighbor[1]];
            if (radius_at(neighbor[0],e.a)!=a.r || radius_at(neighbor[1],e.b)!=a.r || p.sigma!=a.sigma || q.sigma!=a.sigma) continue;
            Pinch K;
            for (int f:{a.L,a.R}) if ((f==p.L || f==p.R) && (f==q.L || f==q.R)) K.A=f;
            if (K.A<0) continue;
            K.B=a.L==K.A?a.R:a.L;
            const int SP=p.L==K.A?p.R:p.L,SQ=q.L==K.A?q.R:q.L;
            if (SP==SQ || SP==K.B || SQ==K.B) continue;
            K.p=neighbor[0]; K.q=neighbor[1]; K.vp=e.a; K.vq=e.b; K.r=a.r; K.sigma=a.sigma;
            std::array<const Face*,3> f{&r.faces[K.A],&r.faces[SP],&r.faces[SQ]};
            const P m=e.k(.5);
            P n3[3];
            for (int j=0;j<3;++j) n3[j]=exterior(*f[j],m,m).n;
            if (std::abs(dot(n3[0],cross(n3[1],n3[2])))<1e-9) continue;
            P c=m+n3[0]*(K.sigma*K.r);
            if (!corner_sphere(f,K.r,K.sigma,m,c,std::max(1.,size))) continue;
            K.c=c;
            const auto vA=exterior(r.faces[K.A],c,m);
            K.T=vA.q; K.nA=vA.n;
            K.sphere=std::abs(distance_until(r.faces[K.B],c)-K.sigma*K.r)<=1e-9*std::max(1.,size);
            pinch_of[i]=K;
        }
        for (auto& [i,K]:pinch_of) {
            roll_of.erase(i);
            chosen[i]=false;
            for (int z=0;z<2;++z) {
                Angle h;
                const int v=z?K.vq:K.vp;
                for (int j:at[v]) (chosen[j]?h.chosen:h.freeform).push_back(j);
                h.kind=7; h.c=K.c; h.G=i; h.R=K.r;
                angles[v]=h;
            }
            if (trace) std::fprintf(stderr,"pinch edge %d: neighbors %d %d, A %d B %d, c (%g,%g,%g) T (%g,%g,%g)\n",i,K.p,K.q,K.A,K.B,
                                    K.c.x,K.c.y,K.c.z,K.T.x,K.T.y,K.T.z);
        }
    }
    for (auto& [i,a]:roll_of) for (int v:{r.edges[i].a,r.edges[i].b}) {
        if (angles.count(v)) continue;
        Angle h;
        for (int j:at[v]) (chosen[j]?h.chosen:h.freeform).push_back(j);
        auto side_faces=[&](int j) { return std::set<int>{left[j],right[j]}; };
        if (h.chosen.size()==2) {
            int x=h.chosen[0],y=h.chosen[1];
            if (dot(touch(x,v,ending(x,v)),touch(y,v,ending(y,v)))<-1+1e-9) h.kind=1;
            else {
                if (h.freeform.size()!=1) throw Unsupported("fillet: corner with two fillets that are not tangent and "+
                                                            std::to_string(h.freeform.size())+" other edges");
                auto& p=roll_of[x];
                auto& q=roll_of[y];
                if (p.sigma!=q.sigma) throw Unsupported("fillet: miter between a convex and a concave fillet");
                int B=-1,n=0;
                for (int f:{p.L,p.R}) if (f==q.L || f==q.R) { B=f; ++n; }
                require(n==1,"fillet: miter without one shared face");
                h.B=B; h.A=p.L==B?p.R:p.L; h.C=q.L==B?q.R:q.L;
                if (side_faces(h.freeform[0])!=std::set<int>{h.A,h.C})
                    throw Unsupported("fillet: miter with a free edge outside the two side faces");
                if (direct) { h.kind=4; h.c=r.points[v]; angles[v]=h; continue; }
                std::array<const Face*,3> f{&r.faces[h.A],&r.faces[h.B],&r.faces[h.C]};
                if (p.r!=q.r) throw Unsupported("fillet: miter between fillets of different radius");
                h.R=p.r;
                P c=start_sphere(f,h.R,p.sigma,r.points[v]);
                require(corner_sphere(f,h.R,p.sigma,r.points[v],c,std::max(1.,size)),"fillet: no ball that touches the three faces of the miter");
                h.c=c; h.kind=4;
            }
        } else if (h.chosen.size()==3 && h.freeform.empty()) {
            std::set<int> faces;
            for (int j:h.chosen) { faces.insert(left[j]); faces.insert(right[j]); }
            require(faces.size()==3,"fillet: corner of three fillets between more than three faces");
            double s=roll_of[h.chosen[0]].sigma;
            for (int j:h.chosen) if (roll_of[j].sigma!=s) throw Unsupported("fillet: mixed corner (convex and concave)");
            if (direct) { h.kind=2; h.c=r.points[v]; angles[v]=h; continue; }
            std::array<const Face*,3> f;
            int k=0;
            for (int x:faces) f[k++]=&r.faces[x];
            // Setback (Varady and Rockwood): with unequal radii every fillet goes smoothly to the largest radius of
            // the corner, and the corner closes with a ball of that radius.
            h.R=0;
            for (int j:h.chosen) h.R=std::max(h.R,roll_of[j].r);
            P c=start_sphere(f,h.R,s,r.points[v]);
            require(corner_sphere(f,h.R,s,r.points[v],c,std::max(1.,size)),"fillet: no ball that touches the three faces");
            h.kind=2; h.c=c;
        } else if (h.chosen.size()==1) {
            int i=h.chosen[0];
            auto& e=r.edges[i];
            if (e.a==e.b) {
                require(dot(touch(i,v,0),touch(i,v,1))<-1+1e-9,"fillet: closed edge with a kink");
                h.kind=1;
            } else {
                auto& a=roll_of[i];
                std::set<int> end;
                for (int j:h.freeform) for (int f:side_faces(j)) if (f!=a.L && f!=a.R) end.insert(f);
                P T=direction(i,ending(i,v));
                if (end.size()>1) {
                    // More faces at the vertex: the fillet ends on the planar face perpendicular to the edge (the side
                    // face that does not border it gets a new edge along that face).
                    std::vector<int> perpendicular;
                    for (int f:end) {
                        auto& d=r.faces[f].d;
                        if (d.kind==Surface::plane && norm(cross(d.z,T))<1e-9) perpendicular.push_back(f);
                    }
                    if (perpendicular.size()!=1) throw Unsupported("fillet: fillet ends between "+std::to_string(end.size())+" faces");
                    h.G=perpendicular.front();
                    h.kind=6;
                    angles[v]=h;
                    continue;
                }
                if (end.size()!=1) throw Unsupported("fillet: fillet ends between "+std::to_string(end.size())+" faces");
                h.G=*end.begin();
                auto& G=r.faces[h.G];
                if (G.d.kind==Surface::plane && norm(cross(G.d.z,T))<1e-9) h.kind=3;
                else {
                    if (h.freeform.size()!=2) throw Unsupported("fillet: slanted end face with "+std::to_string(h.freeform.size())+" free edges");
                    h.kind=5;
                }
            }
        } else throw Unsupported("fillet: corner with "+std::to_string(h.chosen.size())+
                                     " fillets and "+std::to_string(h.freeform.size())+" other edges");
        if (h.kind==1 && !direct) for (int j:h.chosen) if (radius_at(j,v)!=radius_at(h.chosen[0],v))
            throw Unsupported("fillet: tangent chain with different radii");
        // Chamfering: the same corners as the rolling ball, with the chord as section (tangent chain, ball corner,
        // perpendicular and slanted end face, miter). An end face across a vertex with more faces not yet.
        if (chamfer && h.kind!=1 && h.kind!=2 && h.kind!=3 && h.kind!=4 && h.kind!=5)
            throw Unsupported("chamfer: chamfer ends between several faces at one corner (kind "+
                                  std::to_string(h.kind)+")");
        angles[v]=h;
    }

    // A slanted end face on a planar B-spline patch (a ruled surface between two parallel lines, the closing face of a
    // patch solid): the intersection with the fillet may run past the boundary of the patch, where a patch stops. Such
    // a patch is a plane; continue with the plane as surface.
    {
        Hull r2;
        bool flatter=false;
        for (auto& [v,h]:angles) if (h.kind==5 && h.G>=0) {
            const auto e=plane_of((flatter?r2:r).faces[h.G].d,1e-12*std::max(1.,size));
            if (!e) continue;
            if (!flatter) { r2=r; flatter=true; }
            r2.faces[h.G].d=*e;
            if (trace) std::fprintf(stderr,"end face %d: planar patch as plane\n",h.G);
        }
        if (flatter) return edit(r2,choices,size_in,chamfer,first,plan,course);
    }
    // Transition zones: a fillet that ends in a ball corner of larger radius goes smoothly to that radius over a
    // length 4 |R - r| before the transverse plane of the corner center (the slope of the radius stays below 0.8).
    for (auto& [i,a]:roll_of) for (int z=0;z<2;++z) {
        int v=z==0?r.edges[i].a:r.edges[i].b;
        auto& h=angles[v];
        if (direct || h.kind!=2 || h.R==a.r) continue;
        require(r.edges[i].a!=r.edges[i].b,"fillet: setback on a closed edge");
        auto f=[&](double t) { return dot(a.g->touch(t),h.c-a.g->point(t)); };
        double tc;
        if (!root(f,double(z),1e-6,tc,1e-13*a.scale)) throw Unsupported("fillet: setback: transverse plane of the corner ball not found");
        const double fast=norm(a.g->point(tc+1e-4)-a.g->point(tc-1e-4))/2e-4;
        const double dt=4*std::abs(h.R-a.r)/fast;
        a.angle[z]=h.R;
        a.zone[z][0]=z?tc-dt:tc+dt; a.zone[z][1]=tc;
    }
    for (auto& [i,a]:roll_of) if (a.angle[0]>0 && a.angle[1]>0)
        require(a.zone[0][0]<a.zone[1][0],"fillet: setbacks overlap on a short edge");
    for (auto& [i,a]:roll_of) for (int z=0;z<2;++z) if (a.angle[z]>0) {
        double t0=std::min(a.zone[z][0],a.zone[z][1]),t1=std::max(a.zone[z][0],a.zone[z][1]);
        require(t0>-1e-9 && t1<1+1e-9,"fillet: setback longer than the edge");
    }
    if (first) {
        // The transition piece becomes a face of its own: the edge is split where the zone starts, so that the part
        // with fixed radius stays an exact cylinder or torus and the transition face a patch with few knots (a patch
        // over the whole edge needs hundreds). Then again, with every chosen edge as a point.
        std::vector<P> clip;
        for (auto& [i,a]:roll_of) for (int z=0;z<2;++z) if (a.angle[z]>0) {
            double t=a.zone[z][0];
            if (t>1e-9 && t<1-1e-9) clip.push_back(a.g->point(t));
        }
        if (!clip.empty()) {
            std::vector<Choice> k2;
            for (auto& [i,a]:roll_of) {
                const auto& e=r.edges[i];
                double t=.5;
                for (double cand:{.5,.37,.63,.21,.79}) {
                    bool freeform=true;
                    for (P q:clip) freeform=freeform && norm(e.k(cand)-q)>1e-3*std::max(1.,size);
                    if (freeform) { t=cand; break; }
                }
                P q=e.k(t);
                k2.push_back({q,q,true,chamfer?0.:a.r});
            }
            return edit(split(r,clip),k2,size_in,chamfer,false,nullptr,course);
        }
    }

    std::set<std::pair<int,int>> end_open;
    // The work per fillet goes to several threads.
    std::vector<std::pair<const int,Blend>*> rolls;
    for (auto& one_roll:roll_of) rolls.push_back(&one_roll);
    for (const auto* w:rolls) for (const Face* F:{w->second.A,w->second.B,w->second.A0,w->second.B0,&r.faces[left[w->first]],&r.faces[right[w->first]]}) if (F) F->d.prepare();
    const auto each_roll=[&](const std::function<void(std::size_t)>& f) { threads::for_all_when(!trace && rolls.size()>1,rolls.size(),f); };
    // Spine: warm samples and the bounds at the vertices.
    each_roll([&](std::size_t task) {
        const int i=rolls[task]->first;
        Blend& a=rolls[task]->second;
        auto& e=r.edges[i];
        int span=0;
        for (std::size_t j=1;j<e.k.k.size();++j) if (e.k.k[j]>e.k.k[j-1]) ++span;
        const int n=std::clamp(32*span,32,512);
        for (int j=0;j<=n;++j) {
            double t=double(j)/n;
            P c=direct?P{}:a.start(t);
            P p=a.g->point(t),T=a.g->touch(t);
            if (direct) { a.warm.push_back({t,p}); continue; }
            if (!roll(*a.A,*a.B,a.radius(t),a.sigma,p,T,c,a.scale)) {
                if (trace) {
                    auto x=exterior(*a.A,c,p),y=exterior(*a.B,c,p);
                    std::fprintf(stderr,"spine edge %d t %g: no ball, p (%g,%g,%g) c (%g,%g,%g) fA %g fB %g warm %zu\n",i,t,p.x,p.y,p.z,c.x,c.y,c.z,
                                 dot(c-x.q,x.n)-a.sigma*a.radius(t),dot(c-y.q,y.n)-a.sigma*a.radius(t),a.warm.size());
                }
                // No ball at this sample (a piece along a vanishing face reaches past its next face): the sample drops
                // out; whoever still needs the ball there refuses itself (mid).
                if (a.warm.empty()) continue;
                c=a.warm.back().second;
                if (!roll(*a.A,*a.B,a.radius(t),a.sigma,p,T,c,a.scale)) continue;
            }
            a.warm.push_back({t,c});
        }
        require(!a.warm.empty(),"fillet: no ball that touches both faces");
    });
    for (auto& [i,a]:roll_of) {
        auto& e=r.edges[i];
        for (int z=0;z<2;++z) {
            int v=z==0?e.a:e.b;
            auto& h=angles[v];
            a.T[z]=z;
            if (!a.g->smooth.p.empty()) {
                // The smooth guide passes the vertex up to its fit error: the transverse plane through it.
                P hp=r.points[v];
                auto f=[&](double t) { return dot(a.g->touch(t),hp-a.g->point(t)); };
                double t;
                if (root(f,double(z),1e-6,t,1e-13*a.scale)) a.T[z]=t;
            }
            const double t_angle=a.T[z];
            if (!direct && (h.kind==2 || h.kind==4 || h.kind==7)) {
                // The transverse plane through the corner center.
                auto f=[&](double t) { return dot(a.g->touch(t),h.c-a.g->point(t)); };
                double t;
                if (!root(f,double(z),1e-6,t,1e-13*a.scale)) {
                    // Bracket and bisect around the vertex.
                    double lo=z-.5,hi=z+.5,best=none;
                    const int M=200;
                    double tp=lo,fp=f(tp);
                    for (int k=1;k<=M;++k) {
                        double tq=lo+(hi-lo)*k/M,fq=f(tq);
                        if (std::isfinite(fp) && std::isfinite(fq) && (fp<0)!=(fq<0)) {
                            double x0=tp,x1=tq,f0=fp;
                            for (int it=0;it<200 && x1-x0>1e-16;++it) {
                                double xm=(x0+x1)/2,fm=f(xm);
                                if ((fm<0)==(f0<0)) { x0=xm; f0=fm; } else x1=xm;
                            }
                            double x=(x0+x1)/2;
                            if (!std::isfinite(best) || std::abs(x-z)<std::abs(best-z)) best=x;
                        }
                        tp=tq; fp=fq;
                    }
                    if (trace) {
                        std::fprintf(stderr,"corner ball %d (kind %d) edge %d: bisect t %g f %g, corner (%g,%g,%g), edge (%g,%g,%g)-(%g,%g,%g) g%d n%zu\n",v,h.kind,i,best,
                                     std::isfinite(best)?f(best):none,h.c.x,h.c.y,h.c.z,e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,e.k.g,e.k.p.size());
                        for (double s:{-.02,-.01,-.001,-1e-6,0.,1e-6,.001,.01,.02}) {
                            P q=a.g->point(z+s),T=a.g->touch(z+s);
                            std::fprintf(stderr,"   t %g f %g p (%g,%g,%g) T (%g,%g,%g)\n",z+s,f(z+s),q.x,q.y,q.z,T.x,T.y,T.z);
                        }
                    }
                    require(std::isfinite(best) && std::abs(f(best))<1e-10*a.scale,"fillet: corner ball not on the spine");
                    t=best;
                }
                a.T[z]=t;
                P c=a.mid(t);
                if (trace && !(norm(c-h.c)<1e-8*a.scale))
                    std::fprintf(stderr,"corner ball %d (kind %d) edge %d t %g: ball (%g,%g,%g) corner (%g,%g,%g) difference %g\n",v,h.kind,i,t,
                                 c.x,c.y,c.z,h.c.x,h.c.y,h.c.z,norm(c-h.c));
                require(norm(c-h.c)<1e-8*a.scale,"fillet: corner ball not on the spine");
            }
            P c=h.c;
            // No ball at the end of a piece along a vanishing face: the piece ends earlier, in the switch ball (see
            // below); if the end stays open, the fillet refuses.
            if (h.kind!=2 && !a.mid(a.T[z],c)) {
                if (!plan) a.mid(a.T[z]);
                end_open.insert({i,z});
                continue;
            }
            P p=a.g->point(a.T[z]);
            a.tz[z][0]=a.tz[z][1]=a.T[z];
            if (direct) { a.contacts(a.T[z],a.pz[z][0],a.pz[z][1]); continue; }
            a.pz[z][0]=exterior(*a.A,c,p).q;
            a.pz[z][1]=exterior(*a.B,c,p).q;
            if (h.kind==7) {
                // On the shared face up to the pinch point, on the side face up to the vertex.
                auto& K=pinch_of[h.G];
                const int sA=a.L==K.A?0:1;
                (i==K.p?K.footP:K.footQ)=a.pz[z][1-sA];
                if (!K.sphere) {
                    const P cv=a.mid(t_angle),pv=a.g->point(t_angle);
                    a.tz[z][1-sA]=t_angle;
                    a.pz[z][1-sA]=exterior(sA==0?*a.B:*a.A,cv,pv).q;
                }
                a.pz[z][sA]=K.T;
                (i==K.p?K.P0:K.Q0)=a.pz[z][1-sA];
            }
        }
        if (e.a==e.b) { a.pz[1][0]=a.pz[0][0]; a.pz[1][1]=a.pz[0][1]; }
    }

    // Pinched corner next to leaning walls: if the seam between the side face of a neighbor and B is not in the
    // transverse plane through the vertex, the contact point of the neighbor at the vertex (P0, Q0) lies beside the
    // seam, and the planar section of a neighbor that is not a cylinder is not a conic. Then both neighbors end in the
    // transverse plane through the corner center (their end arc, a circle through T) and the pinch face runs round in
    // three pieces: over the side face of p to the seam, over B from seam to seam and over the side face of q. On the
    // side faces its contact curve is that of the neighbor, past the corner center.
    for (auto& [i,K]:pinch_of) if (!K.sphere) {
        const double sch=std::max(1.,size);
        // Also if a neighbor is not a cylinder (its spine is not straight): its planar section is then no conic, its
        // end arc is a circle.
        bool skew=false,seams=true;
        for (int z=0;z<2;++z) {
            const int j=z?K.q:K.p,v=z?K.vq:K.vp;
            const auto& a=roll_of[j];
            const int S=a.L==K.A?a.R:a.L;
            if (a.warm.size()>=2) {
                const P c0=a.warm.front().second,l=one(a.warm.back().second-c0);
                for (auto& [t,c]:a.warm) if (norm(cross(c-c0,l))>1e-9*sch) skew=true;
            }
            for (int e2:at[v]) if (!chosen[e2] && e2!=i && std::set<int>{left[e2],right[e2]}==std::set<int>{S,K.B}) K.seam[z]=e2;
            if (K.seam[z]<0) { seams=false; continue; }
            const auto& k=r.edges[K.seam[z]].k;
            const P x=z?K.Q0:K.P0;
            if (norm(k(closest(k,x))-x)>1e-9*sch) skew=true;
        }
        if (!skew || !seams) continue;
        K.three=true;
        for (int z=0;z<2;++z) {
            const int j=z?K.q:K.p,v=z?K.vq:K.vp,ze=ending(j,v);
            auto& a=roll_of[j];
            const int sA=a.L==K.A?0:1;
            const Face& fS=r.faces[sA==0?a.R:a.L];
            a.tz[ze][1-sA]=a.T[ze];
            a.pz[ze][1-sA]=z?K.footQ:K.footP;
            (z?K.Q0:K.P0)=a.pz[ze][1-sA];
            // Where the seam meets the offset plane of A: there the ball of the neighbor touches the side face at the
            // seam.
            const auto& k=r.edges[K.seam[z]].k;
            const double t0=r.edges[K.seam[z]].a==v?0.:1.;
            auto f=[&](double t) {
                const P x=k(t);
                const auto n=exterior(fS,x,x);
                return distance_until(r.faces[K.A],x+n.n*(K.sigma*K.r))-K.sigma*K.r;
            };
            const int M=400;
            double lo=t0,flo=f(lo),hi=none;
            for (int m=1;m<=M;++m) {
                const double t=t0+(1-2*t0)*m/M,ft=f(t);
                if (std::isfinite(flo) && std::isfinite(ft) && (flo<0)!=(ft<0)) { hi=t; break; }
                lo=t; flo=ft;
            }
            if (!std::isfinite(hi)) throw Unsupported("fillet: pinched corner: the seam does not reach the ball of the neighbor");
            for (int m=0;m<100;++m) {
                const double t=(lo+hi)/2,ft=f(t);
                if ((ft<0)==(flo<0)) { lo=t; flo=ft; } else hi=t;
            }
            (z?K.XQ:K.XP)=k((lo+hi)/2);
        }
        if (trace) std::fprintf(stderr,"pinch edge %d in three pieces: P0 (%g,%g,%g) XP (%g,%g,%g) XQ (%g,%g,%g) Q0 (%g,%g,%g)\n",i,
                                K.P0.x,K.P0.y,K.P0.z,K.XP.x,K.XP.y,K.XP.z,K.XQ.x,K.XQ.y,K.XQ.z,K.Q0.x,K.Q0.y,K.Q0.z);
    }

    // Tangent chain: two fillets join where their spines touch. With a side face perpendicular to the shared face that
    // is the transverse plane through the vertex; if it is slanted (draft) and the neighboring face curved, the touch
    // point lies slightly beside it and the chain would otherwise keep a gap. The touch point: where the ball of b
    // touches the side face of a, so where the distance of its center to that side face is minimal (a simple root of
    // the derivative); then the transverse plane of a through that center.
    if (direct) for (auto& [v,h]:angles) if (h.kind==1 || h.kind==2 || h.kind==4) meet_contacts(r,v,h.chosen,roll_of);
    if (direct) for (auto& [v,h]:angles) if (h.kind==2) {
        // The corner plane goes through the three points where the contact curves meet two by two; h.c: the mirror image
        // of the corner in their centroid, on the other side of that plane.
        P m{};
        for (int j:h.chosen) { const int z=ending(j,v); m=m+roll_of[j].pz[z][0]+roll_of[j].pz[z][1]; }
        h.c=m*(1./3)-r.points[v];
    }
    if (!direct) for (auto& [v,h]:angles) if (h.kind==1 && h.chosen.size()==2) {
        auto& a=roll_of[h.chosen[0]];
        auto& b=roll_of[h.chosen[1]];
        if (a.variable() || b.variable() || a.edge==b.edge) continue;
        const int za=ending(a.edge,v),zb=ending(b.edge,v);
        if (plan && ((over.count(a.edge) && over.count(b.edge)) || (plan->partly && over.count(a.edge)!=over.count(b.edge)))) {
            // Switch of the next face: both pieces end in the transverse plane of the switch ball.
            const P* sphere=nullptr;
            for (auto& c:plan->spheres) {
                bool touches=norm(c-r.points[v])<8*a.r;
                for (const Face* F:{a.A,a.B,b.A,b.B}) touches=touches && std::abs(distance_until(*F,c)-a.sigma*a.r)<1e-8*a.scale;
                if (touches) { sphere=&c; break; }
            }
            if (sphere) {
                for (auto* x:{&a,&b}) {
                    const int z=x==&a?za:zb;
                    auto f=[&](double t) { return dot(x->g->touch(t),*sphere-x->g->point(t)); };
                    double t;
                    require(root(f,double(z),1e-6,t,1e-13*x->scale),"fillet: transition to the next face not on the spine");
                    const P c=x->mid(t),p=x->g->point(t);
                    require(norm(c-*sphere)<1e-8*x->scale,"fillet: transition to the next face not on the spine");
                    end_open.erase({x->edge,z});
                    x->T[z]=t;
                    x->tz[z][0]=x->tz[z][1]=t;
                    x->pz[z][0]=exterior(*x->A,c,p).q;
                    x->pz[z][1]=exterior(*x->B,c,p).q;
                }
                // The same ball: the same contact points (on the shared face and on the seam). A piece that simply
                // rolls on M (partly vanishing face): the side of M.
                auto flank=[&](const Blend& x,const Blend& y) { return over.count(x.edge)?over[x.edge].side:(x.L==over[y.edge].M?0:1); };
                const int sa=flank(a,b),sb=flank(b,a);
                b.pz[zb][sb]=a.pz[za][sa];
                b.pz[zb][1-sb]=a.pz[za][1-sa];
                if (trace) std::fprintf(stderr,"switch %d: edges %d %d, T %g and %g\n",v,a.edge,b.edge,a.T[za],b.T[zb]);
                continue;
            }
        }
        int shared=-1;
        for (int x:{a.L,a.R}) if (x==b.L || x==b.R) shared=x;
        if (shared<0) continue;
        const int SA=a.L==shared?a.R:a.L,SB=b.L==shared?b.R:b.L;
        if (SA==SB) continue;
        // Two pieces of one smooth spline face with a straight seam (ruling): both fillets end where their contact
        // curve crosses the seam (there the same ball touches both pieces).
        if (r.faces[SA].d.kind==Surface::spline && r.faces[SB].d.kind==Surface::spline) {
            if (h.freeform.size()!=1) continue;
            const auto& seam=r.edges[h.freeform[0]].k;
            const P n0=seam(0),n1=seam(1);
            if (!(norm(n1-n0)>0) || recognize({n0,seam(.25),seam(.5),seam(.75),n1},1e-9*a.scale).kind!=1) continue;
            const P sd=one(n1-n0);
            auto slice=[&](Blend& x,int z,int S,double& t)->bool {
                const int flank=x.L==S?0:1;
                auto phi=[&](double tt)->double {
                    P c;
                    if (!x.mid(tt,c)) return none;
                    const P p=x.g->point(tt);
                    const auto u=exterior(flank==0?*x.A:*x.B,c,p);
                    const P m=one(cross(sd,u.n));
                    return dot(u.q-n0,m);
                };
                double t1=x.T[z],t2=x.T[z]+(z==0?.01:-.01),f1=phi(t1),f2=phi(t2);
                for (int it=0;it<60;++it) {
                    if (!std::isfinite(f1) || !std::isfinite(f2) || !(std::abs(f2-f1)>0)) break;
                    const double t3=t2-f2*(t2-t1)/(f2-f1);
                    if (!std::isfinite(t3) || std::abs(t3-x.T[z])>.2) {
                        // On the noise plateau (f1 and f2 differ only in the last bits) the secant shoots away; if f2
                        // is already within the bound, that is the root.
                        if (std::abs(f2)<1e-9*x.scale) break;
                        return false;
                    }
                    t1=t2; f1=f2; t2=t3; f2=phi(t2);
                    if (std::abs(t2-t1)<1e-15) break;
                }
                if (!(std::abs(f2)<1e-9*x.scale)) return false;
                t=t2;
                return true;
            };
            double ta,tb;
            if (!slice(a,za,SA,ta) || !slice(b,zb,SB,tb)) continue;
            if (trace) std::fprintf(stderr,"seam %d: edges %d %d, T %g -> %g and %g -> %g\n",v,a.edge,b.edge,a.T[za],ta,b.T[zb],tb);
            a.T[za]=ta; b.T[zb]=tb;
            for (auto* x:{&a,&b}) {
                const int z=x==&a?za:zb;
                P c=x->mid(x->T[z]),p=x->g->point(x->T[z]);
                x->tz[z][0]=x->tz[z][1]=x->T[z];
                x->pz[z][0]=exterior(*x->A,c,p).q;
                x->pz[z][1]=exterior(*x->B,c,p).q;
            }
            const int ga=a.L==shared?0:1,gb=b.L==shared?0:1;
            b.pz[zb][gb]=a.pz[za][ga];
            b.pz[zb][1-gb]=a.pz[za][1-ga];
            continue;
        }
        P c0;
        if (!a.mid(a.T[za],c0)) continue;
        P cb0;
        if (!b.mid(b.T[zb],cb0)) continue;
        const double before=norm(c0-cb0);
        if (!(before>1e-12*a.scale)) continue;
        const double hd=1e-5;
        auto slope=[&](double t)->double {
            P p,q;
            if (!b.mid(t-hd,p) || !b.mid(t+hd,q)) return none;
            P m;
            if (!b.mid(t,m)) return none;
            const auto n=exterior(r.faces[SA],m,m).n;
            return dot(n,(q-p)*(1/(2*hd)));
        };
        // Secant on the slope from the vertex.
        double t1=b.T[zb],t2=b.T[zb]+(zb==0?.01:-.01),g1=slope(t1),g2=slope(t2);
        bool ok=std::isfinite(g1) && std::isfinite(g2);
        for (int it=0;ok && it<60;++it) {
            if (!(std::abs(g2-g1)>0)) break;
            const double t3=t2-g2*(t2-t1)/(g2-g1);
            if (!std::isfinite(t3) || std::abs(t3-b.T[zb])>.3) { ok=false; break; }
            t1=t2; g1=g2; t2=t3; g2=slope(t2);
            if (!std::isfinite(g2)) { ok=false; break; }
            if (std::abs(t2-t1)<1e-15) break;
        }
        if (!ok) continue;
        const double tb=t2;
        P cb;
        if (!b.mid(tb,cb)) continue;
        // Transverse plane of a through cb: Newton on (c_a(t) - cb).c_a'(t) = 0.
        double ta=a.T[za];
        for (int it=0;it<40;++it) {
            P p,q,m;
            if (!a.mid(ta-hd,p) || !a.mid(ta+hd,q) || !a.mid(ta,m)) { ok=false; break; }
            const P v1=(q-p)*(1/(2*hd)),v2=(q-m*2.+p)*(1/(hd*hd));
            const double g=dot(m-cb,v1),gp=dot(v1,v1)+dot(m-cb,v2);
            if (!(std::abs(gp)>0)) break;
            const double st=-g/gp;
            ta+=std::clamp(st,-.05,.05);
            if (std::abs(st)<1e-15) break;
        }
        P ca;
        if (!ok || !a.mid(ta,ca)) continue;
        const double after=norm(ca-cb);
        if (trace) std::fprintf(stderr,"chain %d: edges %d %d (faces %d %d %d) distance %g -> %g, T %g -> %g and %g -> %g\n",v,a.edge,b.edge,shared,SA,SB,before,after,
                                a.T[za],ta,b.T[zb],tb);
        // Only a small shift (within the radius) is a touch point of the same chain.
        if (!(after<=1e-9*a.scale) || !(after<before) || norm(ca-c0)>a.r || norm(cb-cb0)>b.r) continue;
        a.T[za]=ta; b.T[zb]=tb;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb;
            P c=x->mid(x->T[z]),p=x->g->point(x->T[z]);
            x->tz[z][0]=x->tz[z][1]=x->T[z];
            x->pz[z][0]=exterior(*x->A,c,p).q;
            x->pz[z][1]=exterior(*x->B,c,p).q;
        }
        // The same ball: the same contact points (up to rounding noise).
        const int ga=a.L==shared?0:1,gb=b.L==shared?0:1;
        b.pz[zb][gb]=a.pz[za][ga];
        b.pz[zb][1-gb]=a.pz[za][1-ga];
    }
    require(end_open.empty(),"fillet: no ball that touches both faces");

    // Tangent chain across a smooth seam that arrives slanted in the chain (two approximated surfaces that touch):
    // where the spines touch is then ill-conditioned and the contact ends up beside the seam. Only then: the switch
    // ball is the ball that touches the side face at a point of the seam and also the shared face (a simple root along
    // the seam); both pieces end in its transverse plane and the seam ends at that point.
    if (!chamfer) for (auto& [v,h]:angles) if (h.kind==1 && h.chosen.size()==2 && h.freeform.size()==1) {
        auto& a=roll_of[h.chosen[0]];
        auto& b=roll_of[h.chosen[1]];
        if (a.variable() || b.variable() || a.edge==b.edge) continue;
        const int j=h.freeform[0];
        const auto& nk=r.edges[j].k;
        if (r.edges[j].a==r.edges[j].b) continue;
        const int za=ending(a.edge,v),zb=ending(b.edge,v);
        int shared=-1;
        for (int x:{a.L,a.R}) if (x==b.L || x==b.R) shared=x;
        if (shared<0) continue;
        const int SA=a.L==shared?a.R:a.L,SB=b.L==shared?b.R:b.L;
        if (SA==SB || !((left[j]==SA && right[j]==SB) || (left[j]==SB && right[j]==SA))) continue;
        {
            const P p=nk(.5);
            if (!(norm(cross(normal(SA,p),normal(SB,p)))<1e-6)) continue;
        }
        const double eps=1e-7*std::max(1.,size);
        bool touches=false;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb;
            for (int s=0;s<2;++s) { const P q=x->pz[z][s]; touches=touches || norm(nk(closest(nk,q))-q)<=eps; }
        }
        if (touches) continue;
        const bool around=r.edges[j].b==v;
        auto place=[&](double u) { return around?1-u:u; };
        auto middle=[&](double u) { const P x=nk(place(u)); return x+normal(SA,x)*(a.sigma*a.r); };
        auto g=[&](double u) { return distance_until(r.faces[shared],middle(u))-a.sigma*a.r; };
        const int N=256;
        double up=0,gp=g(0),root_u=-1;
        for (int n=1;n<=N && root_u<0;++n) {
            const double uq=double(n)/N,gq=g(uq);
            if (std::isfinite(gp) && std::isfinite(gq) && (gp<0)!=(gq<0)) {
                double lo=up,hi=uq,flo=gp;
                for (int it=0;it<200 && hi-lo>1e-16;++it) {
                    const double mm=(lo+hi)/2,fm=g(mm);
                    if ((fm<0)==(flo<0)) { lo=mm; flo=fm; } else hi=mm;
                }
                root_u=(lo+hi)/2;
            }
            up=uq; gp=gq;
        }
        if (root_u<0) continue;
        const P cs=middle(root_u),xs=nk(place(root_u));
        double tn[2];
        P cn[2];
        bool ok=true;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb,w=x==&a?0:1;
            auto f=[&](double t) { return dot(x->g->touch(t),cs-x->g->point(t)); };
            ok=ok && root(f,x->T[z],1e-6,tn[w],1e-13*x->scale) && x->mid(tn[w],cn[w]) && norm(cn[w]-cs)<1e-6*x->scale &&
               norm(cs-r.points[v])<8*x->r;
        }
        if (trace) std::fprintf(stderr,"seam switch %d: edges %d %d seam %d u %g ok %d\n",v,a.edge,b.edge,j,root_u,int(ok));
        if (!ok) continue;
        for (auto* x:{&a,&b}) {
            const int z=x==&a?za:zb,w=x==&a?0:1,sg=x->L==shared?0:1;
            x->T[z]=tn[w];
            x->tz[z][0]=x->tz[z][1]=tn[w];
            x->pz[z][sg]=exterior(r.faces[shared],cs,cs).q;
            x->pz[z][1-sg]=xs;
        }
    }

    std::vector<Weld> welds;
    std::map<std::pair<int,int>,P> end_free; // (edge, vertex) -> new end point
    auto face_id=[&](int i) { return nf+i; };
    auto sphere_id=[&](int v) { return nf+nr+v; };

    // Miter: two fillets on a shared face B, free edge between A and C.
    for (auto& [v,h]:angles) if (h.kind==4) {
        auto& a=roll_of[h.chosen[0]];
        auto& b=roll_of[h.chosen[1]];
        int z1=ending(a.edge,v),z2=ending(b.edge,v);
        int sB1=a.L==h.B?0:1,sA1=1-sB1,sB2=b.L==h.B?0:1,sC2=1-sB2;
        double t1s=direct?a.tz[z1][sB1]:a.T[z1],t2s=direct?b.tz[z2][sB2]:b.T[z2];
        P footB=direct?a.pz[z1][sB1]:exterior(r.faces[h.B],h.c,h.c).q;
        double t2guess=t2s,s2=sB2;
        std::map<double,double> t2at{{0.,t2s}}; // t2 along the miter, as starting value
        auto inner=[&](double s) { return (s-sB2)*(sC2-sB2)>0; };
        Trace m;
        // A shallow miter (the edges make a small angle at the vertex, as at the kink between two walls that meet at a
        // few degrees): both fillets then intersect at that angle and an error in the root counts in the intersection
        // point with 1 / sin(angle). The roots proportionally more accurate, so that the intersection line stays
        // within the same bound.
        const double shallow=norm(cross(touch(a.edge,v,z1),touch(b.edge,v,z2)));
        const double sharpness=shallow<0.25?std::max(shallow*shallow,1e-3):1.;
        if (trace && sharpness<1) std::fprintf(stderr,"miter %d: shallow, sin %g\n",v,shallow);
        m.tol=1e-12*a.scale*sharpness; m.dt=1e-7;
        m.h=[&](double sig,double t1) {
            P x;
            try { x=a.point(t1,sB1+(sA1-sB1)*sig); } catch (const Unsupported&) { return none; }
            double t2,d;
            if (!project(b,x,Trace::estimate(t2at,sig),t2,s2,d)) return none;
            t2guess=t2;
            return d;
        };
        m.valid=[&](double) { return inner(s2); };
        m.t[0]=t1s;
        const double sig0=1./16,W=a.width(t1s);
        double t10;
        require(search(m,sig0,t1s-W,t1s+W,t1s,t10),"fillet: miter without an intersection line");
        t2at[sig0]=t2guess;
        // Follow until the contact with A (sig = 1) or until the arc of b reaches its C contact.
        double sigQ=1,prior=sig0;
        bool opC=false;
        auto pastC=[&](double s) { return (s-sC2)*(sB2-sC2)<=0; };
        for (int k=1;;++k) {
            double sig=std::min(1.,sig0+k/32.);
            double t1;
            bool ok=root([&](double x) { return m.h(sig,x); },m.guess(sig),m.dt,t1,m.tol);
            require(ok && (inner(s2) || pastC(s2)),"fillet: miter cannot be followed");
            if (pastC(s2)) {
                double lo=prior,hi=sig;
                for (int it=0;it<100 && hi-lo>1e-15;++it) {
                    double mm=(lo+hi)/2,tm;
                    require(root([&](double x) { return m.h(mm,x); },m.guess(mm),m.dt,tm,m.tol),"fillet: miter cannot be followed");
                    if (pastC(s2)) hi=mm; else { lo=mm; m.t[mm]=tm; t2at[mm]=t2guess; }
                }
                sigQ=lo; opC=true;
                break;
            }
            m.t[sig]=t1;
            t2at[sig]=t2guess;
            prior=sig;
            if (sig>=1) break;
        }
        // Q and its place on b.
        double t1Q=m.t.count(sigQ)?m.t[sigQ]:m.at(sigQ);
        m.h(sigQ,t1Q);
        P Q=a.point(t1Q,sB1+(sA1-sB1)*sigQ);
        double t2Q,s2Q,dQ;
        require(project(b,Q,t2guess,t2Q,s2Q,dQ),"fillet: miter cannot be projected");
        double error=0;
        auto valid_m=m.valid;
        m.valid=[&](double) { return inner(s2) || std::abs(s2-sC2)<1e-6; };
        // Distance to a chamfer (chord in the transverse plane), from t0.
        auto until=[&](const Blend& x,double t0,P q)->double {
            double tq,sq,dq;
            if (!project(x,q,t0,tq,sq,dq)) return none;
            return dq;
        };
        // Two chamfers intersect in a planar curve if one of them is a plane: exact (line or conic); otherwise, and
        // for fillets, the fit.
        auto intersection_line=[&](const std::function<P(double)>& f,P begin,P end,const std::function<double(P)>& res) {
            Curve k;
            double fk=0;
            if (chamfer && planar_slice(f,begin,end,res,1e-10*a.scale,std::max(bound,1e-9*a.scale),k,fk)) { error=fk; return k; }
            return fit_curve(f,bound,begin,end,error);
        };
        Curve M=intersection_line([&](double u) {
            double sig=u*sigQ;
            if (u<=0) return footB;
            double t1=m.t.count(sig)?m.t[sig]:m.at(sig);
            return a.point(t1,sB1+(sA1-sB1)*sig);
        },footB,Q,[&](P x) { return std::max(std::abs(until(a,t1s,x)),std::abs(until(b,t2s,x))); });
        deviation=std::max(deviation,error);
        welds.push_back({M,face_id(a.edge),face_id(b.edge)});
        // From Q along the other side face to the free edge.
        P X=Q;
        double tX=opC?t1Q:t2Q;
        if (!opC) {
            // On A: intersection line of b with A, from s2Q to sC2.
            auto& fA=r.faces[h.A];
            Trace n;
            n.tol=1e-12*a.scale*sharpness; n.dt=1e-7;
            n.h=[&](double s,double t2) {
                try { return distance_until(fA,b.point(t2,s2Q+(sC2-s2Q)*s)); } catch (const Unsupported&) { return none; }
            };
            n.valid=[](double) { return true; };
            n.t[0]=t2Q;
            for (int k=1;k<=32;++k) n.at(k/32.);
            tX=n.t[1.];
            X=b.point(tX,sC2);
            if (norm(X-Q)>tol*10) {
                Curve N=intersection_line([&](double u) {
                    if (u<=0) return Q;
                    double t2=n.t.count(u)?n.t[u]:n.at(u);
                    return b.point(t2,s2Q+(sC2-s2Q)*u);
                },Q,X,[&](P x) { return std::max(std::abs(distance_until(fA,x)),std::abs(until(b,t2Q,x))); });
                deviation=std::max(deviation,error);
                welds.push_back({N,face_id(b.edge),h.A});
            } else X=Q;
            a.tz[z1][sA1]=t1Q; a.pz[z1][sA1]=Q;
            b.tz[z2][sC2]=tX; b.pz[z2][sC2]=X;
        } else {
            // On C: intersection line of a with C, from sigQ to the A contact.
            auto& fC=r.faces[h.C];
            double s1Q=sB1+(sA1-sB1)*sigQ;
            Trace n;
            n.tol=1e-12*a.scale*sharpness; n.dt=1e-7;
            n.h=[&](double s,double t1) {
                try { return distance_until(fC,a.point(t1,s1Q+(sA1-s1Q)*s)); } catch (const Unsupported&) { return none; }
            };
            n.valid=[](double) { return true; };
            n.t[0]=t1Q;
            for (int k=1;k<=32;++k) n.at(k/32.);
            tX=n.t[1.];
            X=a.point(tX,sA1);
            if (norm(X-Q)>tol*10) {
                Curve N=intersection_line([&](double u) {
                    if (u<=0) return Q;
                    double t1=n.t.count(u)?n.t[u]:n.at(u);
                    return a.point(t1,s1Q+(sA1-s1Q)*u);
                },Q,X,[&](P x) { return std::max(std::abs(distance_until(fC,x)),std::abs(until(a,t1Q,x))); });
                deviation=std::max(deviation,error);
                welds.push_back({N,face_id(a.edge),h.C});
            } else X=Q;
            a.tz[z1][sA1]=tX; a.pz[z1][sA1]=X;
            b.tz[z2][sC2]=t2Q; b.pz[z2][sC2]=Q;
        }
        (void)valid_m;
        a.tz[z1][sB1]=t1s; a.pz[z1][sB1]=footB;
        b.tz[z2][sB2]=t2s; b.pz[z2][sB2]=footB;
        end_free[{h.freeform[0],v}]=X;
        if (trace) std::fprintf(stderr,"miter %d: edges %d %d P*(%g,%g,%g) Q(%g,%g,%g) on %s X(%g,%g,%g)\n",v,a.edge,b.edge,
                                h.c.x,h.c.y,h.c.z,Q.x,Q.y,Q.z,opC?"C":"A",X.x,X.y,X.z);
    }

    // Slanted end face G: the fillet ends on its intersection with G (from p[0] on the left side face to p[1] on the right one).
    struct EndSlice { Curve k; P p[2]; double t[2]; };
    auto end_slice=[&](const Blend& a,int z,int v,const Face& G)->EndSlice {
        // The intersection is followed from the side where it crosses the end face normally (if the end face touches a
        // side face, that end is a double root); p runs from there to the other side, s = p or 1 - p.
        bool around=false;
        Trace n;
        n.tol=1e-12*a.scale; n.dt=1e-7;
        n.h=[&](double p,double t) {
            try { return distance_until(G,a.point(t,around?1-p:p)); } catch (const Unsupported&) { return none; }
        };
        n.valid=[](double) { return true; };
        double W=a.width(a.T[z]),t0;
        // First the intersection on the side of the fillet itself (a cylindrical end face can also cut it a second
        // time past the vertex), then on both sides.
        double eps=1e-9*(1+std::abs(a.T[z]));
        // An ordinary root: the slope to t is not (almost) zero.
        auto plain=[&](double t) {
            const double d=1e-4*std::max(1e-6,W);
            double g=std::abs(n.h(0,t+d)-n.h(0,t-d))/(2*d);
            return g>1e-3*a.r/std::max(1e-300,W);
        };
        auto begin=[&]() {
            n.t.clear();
            if ((z==1?search(n,0,a.T[z]-W,a.T[z]+eps,a.T[z],t0):search(n,0,a.T[z]-eps,a.T[z]+W,a.T[z],t0)) && plain(t0)) return true;
            n.t.clear();
            return search(n,0,a.T[z]-W,a.T[z]+W,a.T[z],t0) && plain(t0);
        };
        bool found=begin();
        if (!found) { around=true; found=begin(); }
        if (!found && trace) {
            auto& e=r.edges[a.edge];
            std::fprintf(stderr,"end face %d edge %d (%g,%g,%g)-(%g,%g,%g) z %d: no intersection with a face of kind %d, L %d R %d\n",v,a.edge,
                         e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,z,int(G.d.kind),a.L,a.R);
        }
        if (!found && trace) {
            around=false;
            for (int k=-40;k<=40;++k) {
                double t=a.T[z]+W*k/2.;
                std::fprintf(stderr,"   t %g (%+g W): h(s=0) %g h(.5) %g h(1) %g\n",t,k/2.,n.h(0,t),n.h(.5,t),n.h(1,t));
            }
        }
        require(found,"fillet: fillet does not intersect its end face");
        for (int k=1;k<=32;++k) n.at(k/32.);
        // An end point where the end face touches the side face is a double root: there the secant converges only to
        // the root of the error. Refine with Newton on the derivative to t.
        for (double pv:{0.,1.}) {
            double t=n.t[pv];
            const double d=1e-4*std::max(1e-6,W);
            auto g=[&](double x) { return (n.h(pv,x+d)-n.h(pv,x-d))/(2*d); };
            double h0=std::abs(n.h(pv,t));
            double slope=std::abs(g(t)),plain=std::abs(g(n.t[.5]));
            if (!(slope<1e-3*plain)) continue;
            for (int it=0;it<20;++it) {
                double gt=g(t),g2=(g(t+d)-g(t-d))/(2*d);
                if (!(std::abs(g2)>0)) break;
                double st=-gt/g2;
                if (std::abs(st)>100*d) break;
                t+=st;
                if (std::abs(st)<1e-15*(1+std::abs(t))) break;
            }
            if (std::abs(n.h(pv,t))<=std::max(h0,n.tol)) n.t[pv]=t;
        }
        auto t_at=[&](double s) { double p=around?1-s:s; return n.t.count(p)?n.t[p]:n.at(p); };
        P p0=a.point(t_at(0),0),p1=a.point(t_at(1),1);
        double error=0;
        Curve k;
        bool exact=false;
        if (chamfer && G.d.kind==Surface::plane) {
            // A chamfer (plane, cylinder or cone for a straight or circular spine) cut by a plane: a line or conic,
            // exact if it turns out planar (otherwise the fit).
            auto res=[&](P x)->double {
                double tq,sq,dq;
                if (!project(a,x,t_at(.5),tq,sq,dq)) return none;
                return std::max(std::abs(distance_until(G,x)),std::abs(dq));
            };
            double fk=0;
            exact=planar_slice([&](double u) { return a.point(t_at(u),u); },p0,p1,res,1e-10*a.scale,std::max(bound,1e-9*a.scale),k,fk);
            if (exact) error=fk;
            if (trace) std::fprintf(stderr,"end face %d: chamfer, planar intersection %d error %g\n",v,int(exact),fk);
        } else if (!a.variable() && G.d.kind==Surface::plane) {
            // A cylinder (straight spine, fixed radius) cut by a plane: an elliptical arc, exact as a rational
            // quadratic Bézier. A next fillet along this edge then uses it as a conic (transverse planes perpendicular
            // to the tangent, so that in a tangent chain it closes on the fillet of the straight neighboring edge).
            std::vector<P> c;
            for (int j=0;j<=8;++j) c.push_back(a.mid(a.T[0]+(a.T[1]-a.T[0])*j/8.));
            const P d0=c.back()-c.front();
            if (trace) std::fprintf(stderr,"end face %d: spine %d\n",v,recognize(c,1e-10*a.scale).kind);
            if (norm(d0)>1e-9*a.scale && recognize(c,1e-10*a.scale).kind==1) {
                const P d=one(d0),n=one(G.d.z);
                const double nd=dot(n,d);
                if (std::abs(nd)>1e-6) {
                    const P O=c.front()+d*(dot(n,G.d.o-c.front())/nd);
                    const P w0=p0-O-d*dot(p0-O,d);
                    if (norm(w0)>1e-9*a.scale) {
                        const P e1=one(w0),e2=cross(d,e1);
                        auto E=[&](P e) { return (e-d*(dot(n,e)/nd))*a.r; };
                        const P E1=E(e1),E2=E(e2),w1=p1-O;
                        double th=dmath::atan2(dot(w1,e2),dot(w1,e1));
                        const double hm=th/2,wm=dmath::cos(hm);
                        if (wm>1e-3) {
                            k=nurbs::bezier({p0,O+(E1*dmath::cos(hm)+E2*dmath::sin(hm))*(1/wm),p1},{1,wm,1});
                            double f=0;
                            for (int j=1;j<8;++j) {
                                const P q=k(j/8.),w=q-O-d*dot(q-O,d);
                                f=std::max({f,std::abs(distance_until(G,q)),std::abs(norm(w)-a.r)});
                            }
                            const P m=a.point(t_at(.5),.5);
                            f=std::max(f,norm(k(.5)-m));
                            exact=f<=std::max(bound,1e-9*a.scale) && norm(O+E1-p0)<=1e-9*a.scale;
                            if (trace) std::fprintf(stderr,"end face %d: elliptical arc error %g, start %g, exact %d\n",v,f,norm(O+E1-p0),int(exact));
                            if (exact) error=f;
                        }
                    }
                }
            }
        }
        if (!exact) k=fit_curve([&](double u) { return a.point(t_at(u),u); },bound,p0,p1,error);
        deviation=std::max(deviation,error);
        if (trace) std::fprintf(stderr,"end face %d edge %d z %d T %g W %g rev %d t0 %g t1 %g p0 (%g,%g,%g) p1 (%g,%g,%g) L %d R %d\n",v,a.edge,z,a.T[z],W,int(around),
                                t_at(0),t_at(1),p0.x,p0.y,p0.z,p1.x,p1.y,p1.z,a.L,a.R);
        return {k,{p0,p1},{t_at(0),t_at(1)}};
    };
    for (auto& [v,h]:angles) if (h.kind==5) {
        auto& a=roll_of[h.chosen[0]];
        const int z=ending(a.edge,v);
        const EndSlice end=end_slice(a,z,v,r.faces[h.G]);
        welds.push_back({end.k,face_id(a.edge),h.G});
        for (int s=0;s<2;++s) { a.tz[z][s]=end.t[s]; a.pz[z][s]=end.p[s]; }
        for (int j:h.freeform) {
            int other=left[j]==h.G?right[j]:left[j];
            end_free[{j,v}]=end.p[other==a.L?0:1];
        }
    }

    // Rolling-ball faces and contact curves.
    std::vector<double> off(rolls.size(),0);
    each_roll([&](std::size_t task) {
        const int i=rolls[task]->first;
        Blend& a=rolls[task]->second;
        auto& e=r.edges[i];
        a.Ta=std::min({a.T[0],a.tz[0][0],a.tz[0][1]});
        a.Tb=std::max({a.T[1],a.tz[1][0],a.tz[1][1]});
        if (trace && !(a.Tb>a.Ta))
            std::fprintf(stderr,"fillet of zero length edge %d (%g,%g,%g)-(%g,%g,%g): T %g..%g tz0 %g %g tz1 %g %g L %d R %d corners %d (kind %d) %d (kind %d)\n",i,e.k(0).x,e.k(0).y,e.k(0).z,e.k(1).x,e.k(1).y,e.k(1).z,a.T[0],a.T[1],
                         a.tz[0][0],a.tz[0][1],a.tz[1][0],a.tz[1][1],a.L,a.R,e.a,angles[e.a].kind,e.b,angles[e.b].kind);
        require(a.Tb>a.Ta,"fillet: fillet of zero length");
        int span=0;
        for (std::size_t j=1;j<e.k.k.size();++j) if (e.k.k[j]>e.k.k[j-1]) ++span;
        const int n=std::clamp(32*span,32,512);
        std::vector<P> c,q[2];
        for (int j=0;j<=n;++j) {
            double t=a.Ta+(a.Tb-a.Ta)*j/n;
            P x,qL,qR;
            a.row(t,x,qL,qR);
            c.push_back(x); q[0].push_back(qL); q[1].push_back(qR);
        }
        for (int z=0;z<2;++z) {
            const auto& h=angles.at(z==0?e.a:e.b);
            if (!direct && h.kind==2 && a.T[z]==(z==0?a.Ta:a.Tb)) (z==0?c.front():c.back())=h.c;
        }
        double vt=1e-9*std::max(1.,size);
        Shape spine=recognize(c,vt);
        if (a.variable()) spine.kind=-1;
        // A short piece between two switches along a vanishing face: over such a length a line or a circle cannot be
        // told from the real spine by direction (only by position).
        if ((a.A0 || a.B0) && spine.kind>0 && vt>1e-7*norm(c.back()-c.front())) spine.kind=-1;
        // Own distances: an analytic face only when both contact curves are of the kind of the edge (a straight or circular edge
        // between faces whose angle changes along it gives a ruled surface).
        if (direct) for (auto& row:q) if (const int k=recognize(row,vt).kind;k!=0 && k!=spine.kind) spine.kind=-1;
        a.sense=a.sigma<0;
        bool exact=true;
        if (chamfer && spine.kind>=0 && spine.kind<=2) {
            // Chamfer with an exact surface: plane (straight spine), cone, cylinder or planar ring (circle as spine),
            // through the chords between the contact curves.
            require(spine.kind!=0,"chamfer: edge without length");
            const P qa=q[0][n/2],qb=q[1][n/2],m=(qa+qb)*.5,x0=c[n/2];
            if (spine.kind==1) {
                P long_len=one(c.back()-c.front());
                a.face.kind=Surface::plane; a.face.o=qa;
                a.face.z=one(cross(long_len,qb-qa)); a.face.x=long_len;
            } else {
                const P axis=spine.n;
                auto foot=[&](P x) { return spine.c+axis*dot(x-spine.c,axis); };
                P ca=foot(qa),cb=foot(qb),xa=qa,xb=qb;
                double ra=norm(qa-ca),rb=norm(qb-cb);
                if (std::abs(dot(cb-ca,axis))<=vt) {
                    a.face.kind=Surface::plane; a.face.o=ca; a.face.z=axis; a.face.x=one(qa-ca);
                } else if (std::abs(rb-ra)<=vt) {
                    a.face.kind=Surface::cylinder; a.face.o=ca; a.face.z=one(cb-ca); a.face.r=ra; a.face.x=one(qa-ca);
                } else {
                    if (rb<ra) { std::swap(ca,cb); std::swap(ra,rb); std::swap(xa,xb); }
                    a.face.kind=Surface::cone; a.face.o=ca; a.face.z=one(cb-ca); a.face.r=ra;
                    a.face.angle=dmath::atan2(rb-ra,norm(cb-ca)); a.face.x=one(xa-ca);
                }
            }
            P nn;
            a.face.foot(m,nn,m);
            a.sense=dot(nn,(a.sigma<0)!=direct?m-x0:x0-m)>0;
        } else if (spine.kind==0) {
            a.face.kind=Surface::sphere; a.face.o=c.front(); a.face.r=a.r;
            P z;
            if (recognize(q[0],vt).kind==0) z=one(c.front()-q[0].front());
            else if (recognize(q[1],vt).kind==0) z=one(c.front()-q[1].front());
            else z=one(cross(q[0].front()-c.front(),q[1].front()-c.front()));
            a.face.z=z;
            a.face.x=one(cross(z,std::abs(z.z)<.7?P{0,0,1}:P{1,0,0}));
        } else if (spine.kind==1) {
            a.face.kind=Surface::cylinder; a.face.o=c.front(); a.face.r=a.r;
            a.face.z=one(c.back()-c.front());
            a.face.x=one(cross(a.face.z,std::abs(a.face.z.z)<.7?P{0,0,1}:P{1,0,0}));
        } else if (spine.kind==2) {
            require(spine.R>a.r*(1+1e-12),"fillet: torus with a large radius below the tube radius");
            a.face.kind=Surface::torus; a.face.o=spine.c; a.face.z=spine.n; a.face.R=spine.R; a.face.r=a.r;
            a.face.x=one(c.front()-spine.c);
        } else {
            // Rational B-spline face: per cross section the exact arc as a quadratic piece, the homogeneous rows
            // interpolated cubically along the spine.
            exact=false;
            auto rows=[&](double u)->std::vector<double> {
                double t=a.Ta+(a.Tb-a.Ta)*u;
                P x,qL,qR;
                a.row(t,x,qL,qR);
                P p=qL-x,s=qR-x;
                if (chamfer) { P m=(qL+qR)*.5; return {qL.x,qL.y,qL.z,m.x,m.y,m.z,1.,qR.x,qR.y,qR.z}; }
                double th=dmath::atan2(norm(cross(p,s)),dot(p,s));
                require(th<170*pi/180,"fillet: rolling-ball arc too wide for one rational piece");
                double w=dmath::cos(th/2);
                P m=x+one(p+s)*(a.radius(t)/w);
                return {qL.x,qL.y,qL.z,m.x*w,m.y*w,m.z*w,w,qR.x,qR.y,qR.z};
            };
            auto point=[](const std::vector<double>& h,double v) {
                double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
                return P{(b0*h[0]+b1*h[3]+b2*h[7])/W,(b0*h[1]+b1*h[4]+b2*h[8])/W,(b0*h[2]+b1*h[5]+b2*h[9])/W};
            };
            // Breaks only where the guide leaves its smooth extension.
            std::vector<double> fractions{0.};
            const bool smooth_guide=a.g->chord_guide || !a.g->smooth.p.empty();
            std::vector<double> candidates;
            for (int z=0;z<2;++z) if (!a.g->bez[z]) candidates.push_back(smooth_guide?(z?1+a.g->e1:-a.g->e0):double(z));
            for (double t:candidates) if (t>a.Ta && t<a.Tb) {
                double u=(t-a.Ta)/(a.Tb-a.Ta);
                if (u>1e-6 && u<1-1e-6) fractions.push_back(u);
            }
            std::stable_sort(fractions.begin(),fractions.end());
            fractions.push_back(1.);
            auto row_spacing=[&](const std::vector<double>& x,const std::vector<double>& y) {
                double m=0;
                for (double v:{0.,.25,.5,.75,1.}) m=std::max(m,norm(point(x,v)-point(y,v)));
                return m;
            };
            auto pv=fit_pieces(rows,row_spacing,bound,7,fractions);
            if (!(pv.error<=bound) && !smooth_guide) {
                // A guide in pieces (a conic in rational pieces) has a jump in the parameter speed at its interior
                // knots: break there.
                std::vector<double> b2=fractions;
                b2.pop_back();
                const auto& kk=a.g->k.k;
                for (std::size_t j=1;j+1<kk.size();++j) if (kk[j]>1e-9 && kk[j]<1-1e-9 && kk[j]!=kk[j-1]) {
                    const double u=(kk[j]-a.Ta)/(a.Tb-a.Ta);
                    if (u>1e-6 && u<1-1e-6) b2.push_back(u);
                }
                std::stable_sort(b2.begin(),b2.end());
                b2.push_back(1.);
                if (b2.size()>fractions.size()) {
                    auto pv2=fit_pieces(rows,row_spacing,bound,7,b2);
                    if (trace) std::fprintf(stderr,"rolling-ball face edge %d: %zu breaks in the guide, error %g -> %g\n",i,b2.size()-fractions.size(),pv.error,pv2.error);
                    if (pv2.error<pv.error) pv=std::move(pv2);
                }
            }
            if (!(pv.error<=bound)) {
                // A B-spline surface with interior knots is only finitely smooth across its knot lines: break where a
                // contact curve crosses a knot line, and where the guide (on both surfaces) does: there the direction
                // of the cross section kinks.
                std::vector<double> b3=fractions;
                b3.pop_back();
                for (int s=0;s<2;++s) {
                    const Face& F=r.faces[s?a.R:a.L];
                    if (F.d.kind!=Surface::spline) continue;
                    const std::function<P(double)> contact=[&](double u) {
                        P x,qL,qR;
                        a.row(a.Ta+(a.Tb-a.Ta)*u,x,qL,qR);
                        return s?qR:qL;
                    },guide=[&](double u) { return a.g->point(a.Ta+(a.Tb-a.Ta)*u); };
                    for (const auto* k:{&contact,&guide}) for (double u:node_crossings(F.d.patch,*k)) if (u>1e-6 && u<1-1e-6) b3.push_back(u);
                }
                std::stable_sort(b3.begin(),b3.end());
                std::vector<double> b4;
                for (double u:b3) if (b4.empty() || u-b4.back()>1e-6) b4.push_back(u);
                b4.push_back(1.);
                if (b4.size()>fractions.size()) {
                    auto pv3=fit_pieces(rows,row_spacing,bound,7,b4);
                    if (trace) std::fprintf(stderr,"rolling-ball face edge %d: %zu knot lines, error %g -> %g\n",i,b4.size()-fractions.size(),pv.error,pv3.error);
                    if (pv3.error<pv.error) pv=std::move(pv3);
                }
                // If contact curve and guide cross the same knot line shortly after each other (a ruled surface: the
                // knot line is a ruling), the piece in between is narrower than a knot distance may be. Such a narrow
                // piece gets one cell; if that does not help, merge such breaks.
                auto too_fine=[](const Fitting& q) {
                    for (std::size_t j=1;j<q.knots.size();++j)
                        if (q.knots[j]>q.knots[j-1] && q.knots[j]-q.knots[j-1]<1e-6) return true;
                    return false;
                };
                if (pv.error<=bound && too_fine(pv)) {
                    auto pv4=fit_pieces(rows,row_spacing,bound,7,b4,1e-3);
                    if (trace) std::fprintf(stderr,"rolling-ball face edge %d: narrow pieces with one cell, error %g, too fine %d\n",i,pv4.error,int(too_fine(pv4)));
                    if (pv4.error<=bound) pv=std::move(pv4);
                }
                for (double together:{1e-5,1e-4}) {
                    if (!(pv.error<=bound) || !too_fine(pv)) break;
                    std::vector<double> b5;
                    for (double u:b3) if (u>together && u<1-together && (b5.empty() || u-b5.back()>together)) b5.push_back(u);
                    b5.insert(b5.begin(),0.);
                    b5.push_back(1.);
                    auto pv5=fit_pieces(rows,row_spacing,bound,7,b5,1e-3);
                    if (trace) std::fprintf(stderr,"rolling-ball face edge %d: knot lines within %g merged (%zu), error %g (bound %g), too fine %d\n",i,together,b5.size()-2,pv5.error,bound,int(too_fine(pv5)));
                    if (pv5.error<=bound && !too_fine(pv5)) pv=std::move(pv5);
                }
            }
            if (!(pv.error<=bound) && trace)
                std::fprintf(stderr,"rolling-ball face edge %d not approximated: error %g, L %d (kind %d) R %d (kind %d), T %g..%g, guide chord %d smooth %d\n",i,pv.error,
                             a.L,int(r.faces[a.L].d.kind),a.R,int(r.faces[a.R].d.kind),a.Ta,a.Tb,int(a.g->chord_guide),int(!a.g->smooth.p.empty()));
            if (!(pv.error<=bound)) throw Unsupported("fillet: rolling-ball face not approximated within the bound ("+number(pv.error)+" mm)");
            off[task]=pv.error;
            Patch patch;
            patch.gu=pv.g; patch.gv=2; patch.ku=pv.knots; patch.kv={0,0,0,1,1,1};
            for (auto& h:pv.poles) {
                require(h[6]>1e-4,"fillet: negative weight in the rolling-ball face");
                patch.p.push_back({P{h[0],h[1],h[2]},P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[7],h[8],h[9]}});
                patch.w.push_back({1,h[6],1});
            }
            patch.check();
            a.face.kind=Surface::spline; a.face.patch=patch; a.face.grid.reset(); a.face.checked=nullptr;
            auto j=patch(.5,.5);
            const P out=a.outward(a.Ta+(a.Tb-a.Ta)*.5,j.p);
            a.sense=dot(cross(j.du,j.dv),out)>0;
            for (int s=0;s<2;++s) {
                Curve rail;
                rail.g=pv.g; rail.k=pv.knots;
                for (auto& row:patch.p) rail.p.push_back(row[2*s]);
                rail.w.assign(rail.p.size(),1.);
                double u0=(a.tz[0][s]-a.Ta)/(a.Tb-a.Ta),u1=(a.tz[1][s]-a.Ta)/(a.Tb-a.Ta);
                Curve k=rail;
                if (u0>0 || u1<1) k=subcurve(rail,std::max(0.,u0),std::min(1.,u1));
                k.p.front()=a.pz[0][s]; k.p.back()=a.pz[1][s];
                a.k[s]=k;
                a.zero[s]=false;
            }
            if (trace) std::fprintf(stderr,"fillet edge %d: B-spline %zu x 3 poles, error %g mm\n",i,patch.p.size(),pv.error);
        }
        if (exact) for (int s=0;s<2;++s) {
            Shape v=recognize(q[s],vt);
            if (v.kind==0) { a.zero[s]=true; continue; }
            if (v.kind<0) throw Unsupported("fillet: contact curve on an exact rolling-ball face is not a line or circle");
            P mid;
            {
                P x,qL,qR;
                a.row((a.tz[0][s]+a.tz[1][s])/2,x,qL,qR);
                mid=s?qR:qL;
            }
            a.k[s]=make(v,a.pz[0][s],a.pz[1][s],mid);
        }
        if (trace) std::fprintf(stderr,"fillet edge %d kind %d sigma %g T %g..%g range %g..%g L %d R %d c0 (%g,%g,%g)\n",i,spine.kind,a.sigma,
                                a.T[0],a.T[1],a.Ta,a.Tb,a.L,a.R,c.front().x,c.front().y,c.front().z);
    });
    for (double d:off) deviation=std::max(deviation,d);

    // Pinch faces.
    auto pinch_id=[&](int i) { return nf+nr+int(r.points.size())+i; };
    std::vector<Piece> pinch_pieces;
    // The pinch face in three pieces (see above): every piece a pencil of conics from T to its contact curve on one
    // face (side face of p, B, side face of q); the bounds between the pieces lie in the half-planes through the
    // seams, the outer ones are the end arcs of the neighbors.
    auto pinch_three=[&](int i,Pinch& K) {
        const Face& fA=r.faces[K.A];
        const double sch=std::max(1.,size);
        const P axis=K.nA*K.sigma;
        auto face_in=[&](P x) { P d=x-K.T; return one(d-axis*dot(d,axis)); };
        const P ep=face_in(K.P0),eq=face_in(K.Q0),y=cross(axis,ep);
        double Phi=dmath::atan2(dot(eq,y),dot(eq,ep));
        auto direction_u=[&](double u) { return ep*dmath::cos(u*Phi)+y*dmath::sin(u*Phi); };
        if (dot(direction_u(.5),r.edges[i].k(.5)-K.T)<0) Phi+=Phi>0?-2*pi:2*pi;
        require(std::abs(Phi)<170*pi/180,"fillet: pinched corner too wide");
        auto angle_of=[&](P x) {
            const P e=face_in(x);
            double g=dmath::atan2(dot(e,y),dot(e,ep));
            if (Phi>0 && g<0) g+=2*pi;
            if (Phi<0 && g>0) g-=2*pi;
            return g/Phi;
        };
        const double uP=angle_of(K.XP),uQ=angle_of(K.XQ);
        if (trace) std::fprintf(stderr,"pinch face edge %d in three pieces: angle %g, seams at u %g and %g\n",i,Phi,uP,uQ);
        require(uP>1e-6 && uP<uQ-1e-6 && uQ<1-1e-6,"fillet: pinched corner: the seams do not lie between the end arcs");
        const int zP=roll_of[K.p].L==K.A?roll_of[K.p].R:roll_of[K.p].L,zQ=roll_of[K.q].L==K.A?roll_of[K.q].R:roll_of[K.q].L;
        struct Slice { P b,M; double w=0; };
        // Contact point on F in the half-plane u: x = T + s e + h a on F, with the offset of x on the offset of A.
        auto loose=[&](const Face& F,double u,double& s,double& h)->Slice {
            const P e=direction_u(u);
            auto G=[&](double s1,double h1,double& f1,double& f2,Normal* out=nullptr) {
                const P x=K.T+e*s1+axis*h1;
                const auto nb=exterior(F,x,x);
                f1=dot(x-nb.q,nb.n);
                f2=distance_until(fA,nb.q+nb.n*(K.sigma*K.r))-K.sigma*K.r;
                if (out) *out=nb;
            };
            Normal nb;
            bool ok=false;
            const double d=1e-6*sch;
            for (int it2=0;it2<60;++it2) {
                double f1,f2,a1,a2,b1,b2;
                G(s,h,f1,f2,&nb);
                if (!(std::isfinite(f1) && std::isfinite(f2))) break;
                if (std::abs(f1)<1e-12*sch && std::abs(f2)<1e-12*sch) { ok=true; break; }
                G(s+d,h,a1,a2); G(s,h+d,b1,b2);
                const double j11=(a1-f1)/d,j21=(a2-f2)/d,j12=(b1-f1)/d,j22=(b2-f2)/d,det=j11*j22-j12*j21;
                if (!(std::abs(det)>1e-14)) break;
                s-=(f1*j22-f2*j12)/det;
                h-=(j11*f2-j21*f1)/det;
            }
            if (!ok) throw Unsupported("fillet: pinched corner: no contact point on the side face");
            Slice sn;
            sn.b=nb.q;
            const P dr=cross(nb.n,cross(e,axis));
            const double ds=dot(dr,e),dh=dot(dr,axis),sb=dot(sn.b-K.T,e),hb=dot(sn.b-K.T,axis);
            require(std::abs(dh)>1e-9*std::abs(ds) && std::abs(dh)>0,"fillet: pinched corner: side face parallel to the shared face");
            const double sM=sb-hb/dh*ds;
            require(sM>0 && sb>0,"fillet: pinched corner: degenerate section");
            sn.M=K.T+e*sM;
            sn.w=std::sqrt(std::max(0.,(1+dot(K.nA,nb.n))/2));
            require(sn.w>1e-3,"fillet: pinched corner: arc too wide for one rational piece");
            return sn;
        };
        // The bounding conics: the end arcs of the neighbors and the sections through the seams, exactly through their
        // point.
        auto bound_slice=[&](const Face& F,double u,P x) {
            const P e=direction_u(u);
            double s=dot(x-K.T,e),h=dot(x-K.T,axis);
            Slice sn=loose(F,u,s,h);
            sn.b=x;
            return sn;
        };
        const Slice g0=bound_slice(r.faces[zP],0.,K.P0),gP=bound_slice(r.faces[K.B],uP,K.XP),
                    gQ=bound_slice(r.faces[K.B],uQ,K.XQ),g1=bound_slice(r.faces[zQ],1.,K.Q0);
        auto cone=[&](const Slice& g) { return nurbs::bezier({K.T,g.M,g.b},{1,g.w,1}); };
        struct Part { Surface d; bool sense; Curve rail; };
        auto part=[&](const Face& F,double u0,double u1,const Slice& s0,const Slice& s1)->Part {
            std::map<double,std::pair<double,double>> warm;
            warm[0.]={dot(s0.b-K.T,direction_u(u0)),dot(s0.b-K.T,axis)};
            auto slice=[&](double t)->Slice {
                auto it=warm.lower_bound(t);
                if (it==warm.end() || (it!=warm.begin() && t-std::prev(it)->first<it->first-t)) --it;
                double s=it->second.first,h=it->second.second;
                const Slice sn=loose(F,u0+(u1-u0)*t,s,h);
                warm[t]={s,h};
                return sn;
            };
            for (int k=1;k<=64;++k) slice(k/64.);
            auto rows=[&](double t)->std::vector<double> {
                const auto sn=slice(std::clamp(t,0.,1.));
                return {sn.b.x,sn.b.y,sn.b.z,sn.M.x*sn.w,sn.M.y*sn.w,sn.M.z*sn.w,sn.w};
            };
            auto point=[&](const std::vector<double>& h,double v) {
                double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
                return P{(b0*K.T.x+b1*h[3]+b2*h[0])/W,(b0*K.T.y+b1*h[4]+b2*h[1])/W,(b0*K.T.z+b1*h[5]+b2*h[2])/W};
            };
            auto row_spacing=[&](const std::vector<double>& x,const std::vector<double>& y2) {
                double m=0;
                for (double v:{.25,.5,.75,1.}) m=std::max(m,norm(point(x,v)-point(y2,v)));
                return m;
            };
            auto pv=fit_degree(rows,row_spacing,bound,7,2,512);
            if (!(pv.error<=bound)) throw Unsupported("fillet: pinch face not approximated within the bound ("+number(pv.error)+" mm)");
            deviation=std::max(deviation,pv.error);
            Patch patch;
            patch.gu=pv.g; patch.gv=2; patch.ku=pv.knots; patch.kv={0,0,0,1,1,1};
            for (auto& h:pv.poles) {
                require(h[6]>1e-4,"fillet: negative weight in the pinch face");
                patch.p.push_back({K.T,P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[0],h[1],h[2]}});
                patch.w.push_back({1,h[6],1});
            }
            patch.p.front()={K.T,s0.M,s0.b}; patch.w.front()={1,s0.w,1};
            patch.p.back()={K.T,s1.M,s1.b}; patch.w.back()={1,s1.w,1};
            patch.check();
            Curve rail;
            rail.g=pv.g; rail.k=pv.knots;
            for (auto& row:patch.p) rail.p.push_back(row[2]);
            rail.w.assign(rail.p.size(),1.);
            Surface d;
            d.kind=Surface::spline; d.patch=patch; d.grid.reset(); d.checked=nullptr;
            const auto j=patch(.5,.5);
            const P out=K.sigma>0?K.c-j.p:j.p-K.c;
            if (trace) std::fprintf(stderr,"pinch face edge %d, piece u %g..%g: %zu x 3 poles, error %g mm\n",i,u0,u1,patch.p.size(),pv.error);
            return Part{d,dot(cross(j.du,j.dv),out)>0,rail};
        };
        const Part dP=part(r.faces[zP],0.,uP,g0,gP),dB=part(r.faces[K.B],uP,uQ,gP,gQ),dQ=part(r.faces[zQ],uQ,1.,gQ,g1);
        const Curve sp=cone(g0),cP=cone(gP),cQ=cone(gQ),sq=cone(g1);
        // The end arcs lie on the neighboring fillets.
        for (int z=0;z<2;++z) {
            const auto& neighbor=roll_of[z?K.q:K.p];
            for (double v:{.25,.5,.75}) {
                const P x=(z?sq:sp)(v);
                P n;
                const P foot=neighbor.face.foot(x,n,x);
                if (!(norm(x-foot)<=1e-8*sch)) {
                    if (trace) std::fprintf(stderr,"pinch face edge %d: end arc %d v %g at %g from the neighboring fillet %d\n",i,z,v,norm(x-foot),z?K.q:K.p);
                    throw Unsupported("fillet: pinched corner: end arc not on the neighboring fillet");
                }
            }
        }
        K.b=K.vp==r.edges[i].a?dB.rail:nurbs::times(dB.rail);
        welds.push_back({sp,face_id(K.p),pinch_id(i)});
        welds.push_back({sq,face_id(K.q),pinch_id(i)+2*nr});
        welds.push_back({dP.rail,zP,pinch_id(i)});
        welds.push_back({dQ.rail,zQ,pinch_id(i)+2*nr});
        end_free[{K.seam[0],K.vp}]=K.XP;
        end_free[{K.seam[1],K.vq}]=K.XQ;
        const Part* parts3[3]={&dP,&dB,&dQ};
        nurbs::Loop loops3[3]={{dP.rail,nurbs::times(cP),sp},{dB.rail,nurbs::times(cQ),cP},{dQ.rail,nurbs::times(sq),cQ}};
        for (int s=0;s<3;++s) {
            const Part* dl=parts3[s];
            nurbs::Loop& loop=loops3[s];
            // The loop counter-clockwise about the outward normal.
            const auto j=dl->d.patch(.5,.5);
            const P out=K.sigma>0?K.c-j.p:j.p-K.c;
            P area{};
            std::vector<P> corner_pt;
            for (auto& k:loop) for (int n=0;n<8;++n) corner_pt.push_back(k(n/8.));
            for (std::size_t n=0;n<corner_pt.size();++n) area=area+cross(corner_pt[n]-K.T,corner_pt[(n+1)%corner_pt.size()]-K.T);
            if (dot(area,out)<0) loop=nurbs::times(loop);
            pinch_pieces.push_back(Piece{dl->d,dl->sense,{loop}});
        }
    };
    for (auto& [i,K]:pinch_of) {
        if (K.three) { pinch_three(i,K); continue; }
        const Face& fA=r.faces[K.A];
        const Face& fB=r.faces[K.B];
        const double sch=std::max(1.,size);
        const P axis=K.nA*K.sigma;
        auto face_in=[&](P x) { P d=x-K.T; return one(d-axis*dot(d,axis)); };
        const P ep=face_in(K.P0),eq=face_in(K.Q0),y=cross(axis,ep);
        double Phi=dmath::atan2(dot(eq,y),dot(eq,ep));
        auto direction_u=[&](double u) { return ep*dmath::cos(u*Phi)+y*dmath::sin(u*Phi); };
        if (dot(direction_u(.5),r.edges[i].k(.5)-K.T)<0) Phi+=Phi>0?-2*pi:2*pi;
        require(std::abs(Phi)<170*pi/180,"fillet: pinched corner too wide");
        // Contact point on B in the half-plane u: x = T + s e + h a on B, with the offset of x on the offset of A.
        std::map<double,std::pair<double,double>> warm;
        warm[0.]={dot(K.P0-K.T,ep),dot(K.P0-K.T,axis)};
        struct Slice { P b,M; double w=0; };
        auto slice=[&](double u)->Slice {
            const P e=direction_u(u);
            auto it=warm.lower_bound(u);
            if (it==warm.end() || (it!=warm.begin() && u-std::prev(it)->first<it->first-u)) --it;
            double s=it->second.first,h=it->second.second;
            auto F=[&](double s1,double h1,double& f1,double& f2,Normal* out=nullptr) {
                const P x=K.T+e*s1+axis*h1;
                const auto nb=exterior(fB,x,x);
                f1=dot(x-nb.q,nb.n);
                f2=distance_until(fA,nb.q+nb.n*(K.sigma*K.r))-K.sigma*K.r;
                if (out) *out=nb;
            };
            Normal nb;
            bool ok=false;
            const double d=1e-6*sch;
            for (int it2=0;it2<60;++it2) {
                double f1,f2,a1,a2,b1,b2;
                F(s,h,f1,f2,&nb);
                if (!(std::isfinite(f1) && std::isfinite(f2))) break;
                if (std::abs(f1)<1e-12*sch && std::abs(f2)<1e-12*sch) { ok=true; break; }
                F(s+d,h,a1,a2); F(s,h+d,b1,b2);
                const double j11=(a1-f1)/d,j21=(a2-f2)/d,j12=(b1-f1)/d,j22=(b2-f2)/d,det=j11*j22-j12*j21;
                if (!(std::abs(det)>1e-14)) break;
                s-=(f1*j22-f2*j12)/det;
                h-=(j11*f2-j21*f1)/det;
            }
            if (!ok) throw Unsupported("fillet: pinched corner: no contact point on the side face");
            warm[u]={s,h};
            Slice sn;
            sn.b=nb.q;
            const P dr=cross(nb.n,cross(e,axis));
            const double ds=dot(dr,e),dh=dot(dr,axis),sb=dot(sn.b-K.T,e),hb=dot(sn.b-K.T,axis);
            require(std::abs(dh)>1e-9*std::abs(ds) && std::abs(dh)>0,"fillet: pinched corner: side face parallel to the shared face");
            const double sM=sb-hb/dh*ds;
            require(sM>0 && sb>0,"fillet: pinched corner: degenerate section");
            sn.M=K.T+e*sM;
            sn.w=std::sqrt(std::max(0.,(1+dot(K.nA,nb.n))/2));
            require(sn.w>1e-3,"fillet: pinched corner: arc too wide for one rational piece");
            return sn;
        };
        for (int k=1;k<=64;++k) slice(k/64.);
        auto rows=[&](double u)->std::vector<double> {
            const auto sn=slice(std::clamp(u,0.,1.));
            return {sn.b.x,sn.b.y,sn.b.z,sn.M.x*sn.w,sn.M.y*sn.w,sn.M.z*sn.w,sn.w};
        };
        auto point=[&](const std::vector<double>& h,double v) {
            double b0=(1-v)*(1-v),b1=2*v*(1-v),b2=v*v,W=b0+b1*h[6]+b2;
            return P{(b0*K.T.x+b1*h[3]+b2*h[0])/W,(b0*K.T.y+b1*h[4]+b2*h[1])/W,(b0*K.T.z+b1*h[5]+b2*h[2])/W};
        };
        auto row_spacing=[&](const std::vector<double>& x,const std::vector<double>& y2) {
            double m=0;
            for (double v:{.25,.5,.75,1.}) m=std::max(m,norm(point(x,v)-point(y2,v)));
            return m;
        };
        auto pv=fit_degree(rows,row_spacing,bound,7,2,512);
        if (trace && !(pv.error<=bound)) for (int k=0;k<=32;++k) {
            const auto sn=slice(k/32.);
            std::fprintf(stderr,"pinch face edge %d u %g: b (%.9g,%.9g,%.9g) M (%.9g,%.9g,%.9g) w %.9g\n",i,k/32.,sn.b.x,sn.b.y,sn.b.z,sn.M.x,sn.M.y,sn.M.z,sn.w);
        }
        if (!(pv.error<=bound)) throw Unsupported("fillet: pinch face not approximated within the bound ("+number(pv.error)+" mm)");
        deviation=std::max(deviation,pv.error);
        const auto s0=slice(0),s1=slice(1);
        Patch patch;
        patch.gu=pv.g; patch.gv=2; patch.ku=pv.knots; patch.kv={0,0,0,1,1,1};
        for (auto& h:pv.poles) {
            require(h[6]>1e-4,"fillet: negative weight in the pinch face");
            patch.p.push_back({K.T,P{h[3]/h[6],h[4]/h[6],h[5]/h[6]},P{h[0],h[1],h[2]}});
            patch.w.push_back({1,h[6],1});
        }
        patch.p.front()={K.T,s0.M,K.P0}; patch.w.front()={1,s0.w,1};
        patch.p.back()={K.T,s1.M,K.Q0}; patch.w.back()={1,s1.w,1};
        patch.check();
        Curve rail;
        rail.g=pv.g; rail.k=pv.knots;
        for (auto& row:patch.p) rail.p.push_back(row[2]);
        rail.w.assign(rail.p.size(),1.);
        const Curve sp=nurbs::bezier({K.T,s0.M,K.P0},{1,s0.w,1}),sq=nurbs::bezier({K.T,s1.M,K.Q0},{1,s1.w,1});
        // The side curves lie on the neighboring fillets (exact for a cylinder).
        for (int z=0;z<2;++z) {
            const auto& neighbor=roll_of[z?K.q:K.p];
            for (double v:{.25,.5,.75}) {
                const P x=(z?sq:sp)(v);
                P n;
                const P foot=neighbor.face.foot(x,n,x);
                if (!(norm(x-foot)<=1e-8*sch) && trace)
                    std::fprintf(stderr,"pinch face edge %d: side curve %d v %g at %g from the neighboring fillet %d (kind %d)\n",i,z,v,norm(x-foot),z?K.q:K.p,int(neighbor.face.kind));
                if (!(norm(x-foot)<=1e-8*sch))
                    throw Unsupported("fillet: pinched corner next to a fillet that is not a cylinder");
            }
        }
        K.b=K.vp==r.edges[i].a?rail:nurbs::times(rail);
        welds.push_back({sp,face_id(K.p),pinch_id(i)});
        welds.push_back({sq,face_id(K.q),pinch_id(i)});
        Surface d;
        d.kind=Surface::spline; d.patch=patch; d.grid.reset(); d.checked=nullptr;
        const auto j=patch(.5,.5);
        const P out=K.sigma>0?K.c-j.p:j.p-K.c;
        nurbs::Loop loop{rail,nurbs::times(sq),sp};
        // The loop counter-clockwise about the outward normal.
        P area{};
        std::vector<P> corner_pt;
        for (auto& k:loop) for (int n=0;n<8;++n) corner_pt.push_back(k(n/8.));
        for (std::size_t n=0;n<corner_pt.size();++n) area=area+cross(corner_pt[n]-K.T,corner_pt[(n+1)%corner_pt.size()]-K.T);
        if (dot(area,out)<0) loop=nurbs::times(loop);
        pinch_pieces.push_back(Piece{d,dot(cross(j.du,j.dv),out)>0,{loop}});
        if (trace) std::fprintf(stderr,"pinch face edge %d: %zu x 3 poles, error %g mm, angle %g\n",i,patch.p.size(),pv.error,Phi);
    }

    // The plane through the three points where the contact curves of a corner of three chamfers meet two by two.
    auto corner_plane=[&](int v,const Angle& h) {
        std::vector<P> p;
        for (int j:h.chosen) for (P q:roll_of[j].pz[ending(j,v)])
            if (std::none_of(p.begin(),p.end(),[&](P x) { return norm(x-q)<=tol; })) p.push_back(q);
        require(p.size()==3 && norm(cross(p[1]-p[0],p[2]-p[0]))>tol*tol,"chamfer: a corner of three chamfers without a plane");
        Face G;
        G.d.kind=Surface::plane; G.d.o=p[0]; G.d.x=one(p[1]-p[0]); G.d.z=one(cross(p[1]-p[0],p[2]-p[0]));
        return G;
    };
    // End arcs: tangent chains, ball corners and perpendicular end faces.
    for (auto& [i,a]:roll_of) for (int z=0;z<2;++z) {
        int v=z==0?r.edges[i].a:r.edges[i].b;
        auto& h=angles[v];
        if (h.kind!=1 && h.kind!=2 && h.kind!=3 && h.kind!=6) continue;
        P c=h.kind==2?h.c:a.mid(a.T[z]);
        bool zero;
        // As the rolling-ball face runs through it: at b from R to L, at a from L to R.
        Curve k;
        if (chamfer) {
            P b=z==1?a.pz[1][1]:a.pz[0][0],e=z==1?a.pz[1][0]:a.pz[0][1];
            zero=norm(e-b)<=tol;
            if (!zero) k=nurbs::line(b,e);
            if (direct && h.kind==2 && !zero && a.face.kind!=Surface::plane) {
                // A curved chamfer ends on its intersection with the plane of the corner.
                const EndSlice end=end_slice(a,z,v,corner_plane(v,h));
                for (int s=0;s<2;++s) if (!(norm(end.p[s]-a.pz[z][s])<=1e-9*a.scale))
                    throw Unsupported("chamfer: a curved chamfer does not end in one arc on the plane of its corner");
                k=z==1?nurbs::times(end.k):end.k;
                k.p.front()=b; k.p.back()=e;
            }
        } else k=z==1?end_arc(c,a.pz[1][1],a.pz[1][0],tol,zero):end_arc(c,a.pz[0][0],a.pz[0][1],tol,zero);
        if (zero) { require(h.kind!=2,"fillet: end arc of zero length at a ball corner"); continue; }
        int other=-1;
        if (h.kind==1) {
            other=face_id(i);
            for (int j:h.chosen) if (j!=i) other=face_id(j);
        } else if (h.kind==2) other=sphere_id(v);
        else other=h.G;
        welds.push_back({k,face_id(i),other});
    }

    // End face across a vertex with more faces: the side face that does not border the end face gets an edge along the
    // end face from the vertex to its contact point.
    for (auto& [v,h]:angles) if (h.kind==6) {
        int i=h.chosen[0];
        auto& a=roll_of[i];
        int z=ending(i,v);
        for (int s=0;s<2;++s) {
            int S=s?a.R:a.L;
            bool borders=false;
            for (int j:h.freeform) borders=borders || std::set<int>{left[j],right[j]}==std::set<int>{S,h.G};
            if (borders) continue;
            require(r.faces[S].d.kind==Surface::plane,"fillet: side face next to an end face across the corner is not planar");
            if (norm(a.pz[z][s]-r.points[v])>tol) welds.push_back({nurbs::line(r.points[v],a.pz[z][s]),S,h.G});
        }
    }

    // Close loops with welds of the face.
    auto fill=[&](int f,P p,P q,nurbs::Loop& out)->bool {
        if (norm(p-q)<=tol*10) return true;
        std::vector<int> path;
        std::vector<bool> op(welds.size(),false);
        std::function<bool(P,int)> further=[&](P x,int depth)->bool {
            if (norm(x-q)<=tol*10) return true;
            if (depth==4) return false;
            for (std::size_t j=0;j<welds.size();++j) if (!op[j] && (welds[j].f1==f || welds[j].f2==f)) {
                auto& k=welds[j].k;
                for (int around=0;around<2;++around) {
                    P b=around?k.p.back():k.p.front(),e=around?k.p.front():k.p.back();
                    if (norm(b-x)>tol*10) continue;
                    op[j]=true; path.push_back(around?-int(j)-1:int(j)+1);
                    if (further(e,depth+1)) return true;
                    op[j]=false; path.pop_back();
                }
            }
            return false;
        };
        if (!further(p,0)) return false;
        for (int id:path) { auto& k=welds[std::abs(id)-1].k; out.push_back(id>0?k:nurbs::times(k)); }
        return true;
    };
    auto close=[&](int f,const nurbs::Loop& loop)->nurbs::Loop {
        nurbs::Loop is_closed;
        for (std::size_t j=0;j<loop.size();++j) {
            is_closed.push_back(loop[j]);
            P p=loop[j].p.back(),q=loop[(j+1)%loop.size()].p.front();
            if (!fill(f,p,q,is_closed)) {
                if (trace) {
                    std::fprintf(stderr,"gap in face %d from (%.12g,%.12g,%.12g) to (%.12g,%.12g,%.12g); welds of this face:\n",f,p.x,p.y,p.z,q.x,q.y,q.z);
                    for (auto& l:welds) if (l.f1==f || l.f2==f)
                        std::fprintf(stderr,"   (%.12g,%.12g,%.12g)-(%.12g,%.12g,%.12g) %d %d\n",l.k.p.front().x,l.k.p.front().y,l.k.p.front().z,
                                     l.k.p.back().x,l.k.p.back().y,l.k.p.back().z,l.f1,l.f2);
                }
                throw Unsupported("fillet: gap in a loop after filleting");
            }
        }
        return is_closed;
    };
    auto new_end=[&](int j,int v,P& p)->bool {
        auto f=end_free.find({j,v});
        if (f!=end_free.end()) { p=f->second; return true; }
        auto it=angles.find(v);
        if (it==angles.end()) return false;
        auto& k=r.edges[j].k;
        for (int i:it->second.chosen) {
            auto& a=roll_of[i];
            for (int z=0;z<2;++z) {
                if ((z==0?r.edges[i].a:r.edges[i].b)!=v) continue;
                for (int s=0;s<2;++s) {
                    P q=a.pz[z][s];
                    double t=closest(k,q);
                    if (norm(k(t)-q)<=1e-7*std::max(1.,size)) { p=q; return true; }
                }
            }
        }
        // A concave edge: the contact lies beyond the vertex, on the edge continued (the intersection of the same two faces).
        const bool begin=r.edges[j].a==v;
        if (it->second.kind==3 && r.edges[j].a!=r.edges[j].b) for (int i:it->second.chosen) for (int z=0;z<2;++z) {
            if ((z==0?r.edges[i].a:r.edges[i].b)!=v) continue;
            const auto [end,T]=k.touch(begin?0.:1.);
            for (P q:roll_of[i].pz[z]) {
                if (!(dot(q-end,T)*(begin?-1:1)>1e-7*std::max(1.,size)*norm(T))) continue;
                try {
                    const Curve longer=extend_begin(begin?k:nurbs::times(k),q);
                    if (norm(longer(closest(longer,q))-q)<=1e-7*std::max(1.,size)) { p=q; return true; }
                } catch (const Unsupported&) {} // no continuation up to q: not this edge
            }
        }
        if (it->second.kind==6) return false; // edge of another face at the vertex: stays
        if (trace) {
            const P h=r.points[v];
            std::fprintf(stderr,"edge %d at vertex %d (%g,%g,%g) kind %d, (%g,%g,%g)-(%g,%g,%g):\n",j,v,h.x,h.y,h.z,it->second.kind,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z);
            for (int i:it->second.chosen) {
                auto& a=roll_of[i];
                for (int z=0;z<2;++z) {
                    if ((z==0?r.edges[i].a:r.edges[i].b)!=v) continue;
                    for (int s2=0;s2<2;++s2) { P q=a.pz[z][s2]; std::fprintf(stderr,"   edge %d z %d s %d contact (%g,%g,%g) distance %g\n",i,z,s2,q.x,q.y,q.z,norm(k(closest(k,q))-q)); }
                }
            }
        }
        throw Unsupported("fillet: edge that is not chosen does not touch the fillet at its contact curve");
    };

    // Vanished faces: the seam to the next face becomes the contact curve on it (the pieces in the order and direction
    // of the seam); a seam between two next faces ends on the contact curve.
    std::map<int,std::vector<std::pair<double,Curve>>> replace;
    std::set<int> seam_away;
    for (int M:away) for (auto& l:r.faces[M].loops) for (int id:l) if (!chosen[std::abs(id)-1]) seam_away.insert(std::abs(id)-1);
    // Partly vanished faces: the seam stays outside the switch points.
    std::set<int> seam_partly,seam_choose=seam_away;
    for (int M:partly_M) for (auto& l:r.faces[M].loops) for (int id:l) if (!chosen[std::abs(id)-1]) seam_choose.insert(std::abs(id)-1);
    for (auto& [i,o]:over) {
        auto& a=roll_of[i];
        if (a.zero[o.side]) continue;
        const Curve& kc=a.k[o.side];
        const P mid=kc(.5);
        int best=-1;
        double d=1e300,tb=0;
        for (int m:seam_choose) {
            if (!((left[m]==o.M && right[m]==o.F) || (left[m]==o.F && right[m]==o.M))) continue;
            const double t=closest(r.edges[m].k,mid),x=norm(r.edges[m].k(t)-mid);
            if (x<d) { d=x; best=m; tb=t; }
        }
        require(best>=0,"fillet: vanishing face without a seam to the next face");
        const bool around=dot(chord(kc,.5),chord(r.edges[best].k,tb))<0;
        replace[best].push_back({tb,around?nurbs::times(kc):kc});
        if (partly_M.count(o.M)) seam_partly.insert(best);
    }
    // The seam of a partly vanished face: its pieces outside the contact curves, and (for the next face) the contact
    // curves in between.
    auto seam_pieces=[&](int m,bool included) {
        nurbs::Loop out2;
        const Curve& k=r.edges[m].k;
        double cur=0;
        P pc=k.p.front();
        auto piece=[&](double t0,P p0,double t1,P p1) {
            if (!(t1-t0>1e-9)) return;
            Curve d2=subcurve(k,t0,t1);
            d2.p.front()=p0; d2.p.back()=p1;
            out2.push_back(d2);
        };
        for (auto& x:replace[m]) {
            const P p0=x.second.p.front(),p1=x.second.p.back();
            const double t0=closest(k,p0),t1=closest(k,p1);
            require(norm(k(t0)-p0)<=1e-7*std::max(1.,size) && norm(k(t1)-p1)<=1e-7*std::max(1.,size) && t0>=cur-1e-9 && t1>t0,
                "fillet: contact curve does not end on the seam of the partly vanishing face");
            piece(cur,pc,t0,p0);
            if (included) out2.push_back(x.second);
            cur=t1; pc=p1;
        }
        piece(cur,pc,1,k.p.back());
        return out2;
    };
    for (auto& [m,row]:replace)
        std::stable_sort(row.begin(),row.end(),[](const std::pair<double,Curve>& x,const std::pair<double,Curve>& y) { return x.first<y.first; });
    for (int m:seam_away) for (int v:{r.edges[m].a,r.edges[m].b}) {
        if (angles.count(v)) continue;
        for (int j:at[v]) {
            if (seam_away.count(j) || chosen[j] || end_free.count({j,v})) continue;
            const auto& k=r.edges[j].k;
            double d=1e300;
            P p;
            for (auto& [i,o]:over) {
                auto& a=roll_of[i];
                for (int z=0;z<2;++z) {
                    const P q=a.pz[z][o.side];
                    const double x=norm(k(closest(k,q))-q);
                    if (x<d) { d=x; p=q; }
                }
            }
            if (trace && !(d<=1e-7*std::max(1.,size))) std::fprintf(stderr,"vanishing face: seam %d at vertex %d at %g from the contact curve\n",j,v,d);
            if (!(d<=1e-7*std::max(1.,size)))
                throw Unsupported("fillet: seam of the next face does not cross the contact curve at a corner");
            end_free[{j,v}]=p;
        }
    }

    std::vector<Piece> out;
    for (int f=0;f<nf;++f) {
        if (away.count(f)) continue;
        auto& F=r.faces[f];
        Piece s{F.d,F.sense,{}};
        std::vector<nurbs::Loop> series,whole_loop;
        for (auto& l:F.loops) {
            nurbs::Loop loop;
            for (int id:l) {
                int i=std::abs(id)-1;
                if (seam_partly.count(i)) {
                    auto row=seam_pieces(i,!partly_M.count(f));
                    if (id>0) for (auto& x:row) loop.push_back(x);
                    else for (auto x=row.rbegin();x!=row.rend();++x) loop.push_back(nurbs::times(*x));
                    continue;
                }
                if (seam_away.count(i)) {
                    if (auto vv=replace.find(i);vv!=replace.end()) {
                        const auto& row=vv->second;
                        if (id>0) for (auto& x:row) loop.push_back(x.second);
                        else for (auto x=row.rbegin();x!=row.rend();++x) loop.push_back(nurbs::times(x->second));
                    }
                    continue;
                }
                if (auto kn=pinch_of.find(i);kn!=pinch_of.end()) {
                    // On A the contact curves pinch together; on B the contact curve of the pinch face.
                    if (f==kn->second.B) loop.push_back(id>0?kn->second.b:nurbs::times(kn->second.b));
                    continue;
                }
                if (chosen[i]) {
                    auto& a=roll_of[i];
                    if (partly_M.count(f) && over.count(i) && over[i].M==f) continue;  // here the face has vanished
                    int z=f==a.L?0:1;
                    if (!a.zero[z]) loop.push_back(id>0?a.k[z]:nurbs::times(a.k[z]));
                    continue;
                }
                auto& e=r.edges[i];
                Curve k=e.k;
                P pa,pb;
                bool after=new_end(i,e.a,pa),nb=new_end(i,e.b,pb);
                if (after || nb) {
                    // A new end past the end of the edge (an end face that cuts the fillet only past the vertex):
                    // extend the edge along its own end cell.
                    const double far=1e-5*std::max(1.,size);
                    if (after && norm(k(closest(k,pa))-pa)>far && closest(k,pa)==0) k=extend_begin(k,pa);
                    if (nb && norm(k(closest(k,pb))-pb)>far && closest(k,pb)==1) k=nurbs::times(extend_begin(nurbs::times(k),pb));
                    double t0=after?closest(k,pa):0,t1=nb?closest(k,pb):1;
                    if (trace && !(t0<t1))
                        std::fprintf(stderr,"face %d edge %d (%g,%g,%g)-(%g,%g,%g): t0 %g t1 %g pa (%g,%g,%g) pb (%g,%g,%g)\n",f,i,k(0).x,k(0).y,k(0).z,k(1).x,k(1).y,k(1).z,
                                     t0,t1,pa.x,pa.y,pa.z,pb.x,pb.y,pb.z);
                    // The contact curves pass exactly through the other vertex: nothing is left of the edge.
                    if (!(t0<t1) && norm((after?pa:k(0))-(nb?pb:k(1)))<=1e-9*std::max(1.,size)) continue;
                    k=subcurve(k,t0,t1);
                    if (after) k.p.front()=pa;
                    if (nb) k.p.back()=pb;
                }
                loop.push_back(id>0?k:nurbs::times(k));
            }
            if (partly_M.count(f) && !loop.empty()) {
                // The face falls apart where it has vanished: every closed sequence of curves is a face of its own.
                const double gap=1e-7*std::max(1.,size);
                nurbs::Loop part;
                std::vector<nurbs::Loop> parts;
                for (std::size_t j=0;j<loop.size();++j) {
                    part.push_back(loop[j]);
                    if (norm(loop[j].p.back()-loop[(j+1)%loop.size()].p.front())>gap) { parts.push_back(part); part.clear(); }
                }
                if (!part.empty()) {
                    // The sequence runs round: the tail piece belongs before the first part.
                    if (parts.empty()) parts.push_back(part);
                    else { part.insert(part.end(),parts[0].begin(),parts[0].end()); parts[0]=part; }
                }
                // A loop without a gap stays a loop of the face; the other sequences go to the face.
                if (parts.size()==1 && norm(parts[0].back().p.back()-parts[0].front().p.front())<=gap && part.size()==loop.size()) whole_loop.push_back(parts[0]);
                else for (auto& d2:parts) series.push_back(d2);
                continue;
            }
            if (!loop.empty()) s.loops.push_back(close(f,loop));
        }
        if (partly_M.count(f)) {
            // Sequences that join belong to the same loop (a face with gaps in its boundary; also sequences from
            // different loops: the fillet connects the hole to the outer boundary). Every closed sequence is a face of
            // its own.
            const double gap=1e-7*std::max(1.,size);
            for (std::size_t x=0;x<series.size();++x) {
                bool further=true;
                while (further && norm(series[x].back().p.back()-series[x].front().p.front())>gap) {
                    further=false;
                    for (std::size_t y=x+1;y<series.size();++y) if (norm(series[y].front().p.front()-series[x].back().p.back())<=gap) {
                        series[x].insert(series[x].end(),series[y].begin(),series[y].end());
                        series.erase(series.begin()+std::ptrdiff_t(y));
                        further=true;
                        break;
                    }
                }
            }
            for (auto& d2:series) {
                if (trace) for (auto& x:d2) std::fprintf(stderr,"partly vanished face %d: piece (%.9g,%.9g,%.9g)-(%.9g,%.9g,%.9g)\n",f,x.p.front().x,x.p.front().y,x.p.front().z,x.p.back().x,x.p.back().y,x.p.back().z);
                if (trace) std::fprintf(stderr,"partly vanished face %d: end of part\n",f);
                require(norm(d2.back().p.back()-d2.front().p.front())<=gap,"fillet: partly vanished face does not close");
            }
            if (series.size()>1 && !whole_loop.empty()) throw Unsupported("fillet: partly vanished face falls apart and still has a whole loop");
            if (series.size()<=1) {
                Piece one{F.d,F.sense,{}};
                for (auto& d2:series) one.loops.push_back(close(f,d2));
                for (auto& d2:whole_loop) one.loops.push_back(close(f,d2));
                if (!one.loops.empty()) out.push_back(one);
            } else for (auto& d2:series) out.push_back(Piece{F.d,F.sense,{close(f,d2)}});
        }
        if (!s.loops.empty()) out.push_back(s);
    }
    // Tangency by construction (Hull::touch): the rolling-ball face touches the two faces the ball rolls on (the
    // envelope of the balls touches each face in the contact curve), a ball corner the fillets of its radius that run
    // into it. Only analytic surfaces of a fillet of fixed radius; a chamfer touches nothing.
    std::vector<Touch> facts;
    auto analytic=[](const Surface& d) { return d.kind!=Surface::spline && !(d.kind==Surface::torus && d.R<0); };
    for (auto& [i,a]:roll_of) {
        nurbs::Loop loop;
        if (!a.zero[1]) loop.push_back(a.k[1]);
        if (!a.zero[0]) loop.push_back(nurbs::times(a.k[0]));
        require(!loop.empty(),"fillet: rolling-ball face without contact curves");
        out.push_back(Piece{a.face,a.sense,{close(face_id(i),loop)}});
        if (!chamfer && !a.variable() && analytic(a.face))
            for (const Face* F:{a.A,a.B}) if (analytic(F->d)) facts.push_back(Touch{a.face,F->d});
    }
    // Two fillets of one radius in a tangent chain touch along the section they share where the faces under them go on
    // smoothly: the moved faces then have one tangent plane there, so their intersection (the spine) one direction.
    auto goes_on=[&](const Face* F,const Blend& b) {
        auto of=[](const Face* f) { return rolling_ball::analytic(f->d,f->sense); };
        for (const Face* G:{b.A,b.B}) if (F==G || (analytic(F->d) && analytic(G->d) && tangent(r,of(F),of(G)))) return true;
        return false;
    };
    if (!chamfer) for (auto& [v,h]:angles) if (h.kind==1 && h.chosen.size()==2) {
        const auto a=roll_of.find(h.chosen[0]),b=roll_of.find(h.chosen[1]);
        if (a==roll_of.end() || b==roll_of.end() || a->second.variable() || b->second.variable()) continue;
        const auto &x=a->second,&y=b->second;
        if (analytic(x.face) && analytic(y.face) && goes_on(x.A,y) && goes_on(x.B,y)) facts.push_back(Touch{x.face,y.face});
    }
    for (auto& s:pinch_pieces) out.push_back(s);
    // Ball corners.
    for (auto& [v,h]:angles) if (h.kind==2) {
        std::vector<Curve> arcs;
        for (auto& l:welds) if (l.f2==sphere_id(v)) arcs.push_back(nurbs::times(l.k));
        require(!arcs.empty(),"fillet: ball corner without arcs");
        nurbs::Loop loop{arcs[0]};
        std::vector<bool> op(arcs.size(),false); op[0]=true;
        for (std::size_t n=1;n<arcs.size();++n) {
            bool ok=false;
            for (std::size_t j=0;j<arcs.size() && !ok;++j) if (!op[j] && norm(arcs[j].p.front()-loop.back().p.back())<=tol*10) {
                loop.push_back(arcs[j]); op[j]=true; ok=true;
            }
            require(ok,"fillet: ball corner not closed");
        }
        Surface d;
        if (chamfer) {
            // Three chamfers at one corner: each ends in the transverse plane through the center of the corner ball
            // with the chord between two of its touch points; the three chords close the triangle through the three
            // touch points (the chord of the sphere piece), a plane. Outward normal like that of the ball.
            require(loop.size()==3,"chamfer: corner of three chamfers without three chords");
            const P p0=loop[0].p.front(),p1=loop[1].p.front(),p2=loop[2].p.front();
            P n=cross(p1-p0,p2-p0);
            require(norm(n)>tol*tol,"chamfer: corner of three chamfers without a plane");
            n=one(n);
            if (dot(n,p0-h.c)<0) n=n*-1.;
            d.kind=Surface::plane; d.o=p0; d.z=n; d.x=one(p1-p0);
            out.push_back(Piece{d,roll_of[h.chosen[0]].sigma<0,{loop}});
            continue;
        }
        d.kind=Surface::sphere; d.o=h.c; d.r=h.R;
        // The corner piece around the equator of its sphere, far from both poles.
        P m{};
        for (auto& k:loop) for (int j=0;j<8;++j) m=m+one(k(j/8.)-h.c);
        d.x=one(m);
        P axis=std::abs(d.x.x)<=std::abs(d.x.y) && std::abs(d.x.x)<=std::abs(d.x.z)?P{1,0,0}:std::abs(d.x.y)<=std::abs(d.x.z)?P{0,1,0}:P{0,0,1};
        d.z=one(cross(d.x,axis));
        out.push_back(Piece{d,roll_of[h.chosen[0]].sigma<0,{loop}});
        for (int j:h.chosen) if (auto a=roll_of.find(j);a!=roll_of.end())
            if (!a->second.variable() && a->second.r==h.R && analytic(a->second.face)) facts.push_back(Touch{d,a->second.face});
    }
    Hull created=sew(out);
    created.deviation=deviation;
    created.touch=std::move(facts);
    return created;
}
}

Hull fillet_edges(const Hull& r,const std::vector<Choice>& choices,double radius) {
    Hull u=edit(r,choices,radius,false);
    inherit_touch(u,r);
    return u;
}
Hull fillet_edges(const Hull& r,const std::vector<Choice>& choices,const std::vector<std::pair<P,double>>& course) {
    require(!course.empty(),"fillet: empty variation");
    double largest=0;
    for (auto& v:course) largest=std::max(largest,v.second);
    return edit(r,choices,largest,false,true,nullptr,&course);
}
Hull chamfer_edges(const Hull& r,const std::vector<Choice>& choices) {
    double largest=0;
    for (auto& k:choices) if (k.setback) largest=std::max({largest,k.setback->left,k.setback->right});
    Hull u=edit(r,choices,largest,true);
    inherit_touch(u,r);
    return u;
}
Hull chamfer_edges(const Hull& r,const std::vector<Choice>& choices,double distance) {
    Hull u=edit(r,choices,distance,true);
    inherit_touch(u,r);
    return u;
}
}
