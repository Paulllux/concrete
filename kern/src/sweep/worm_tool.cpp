// A screw thread as tool, rotating about its own axis while the workpiece rotates. A full cycle leaves a
// two-dimensional contact problem. All distances internally in rise per radian.
#include "sweep/sweep_body.h"
#include "sweep/swept_axis_shape.h"
#include <map>
#include <memory>
#include <tuple>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {
template<class F> double root(double l,double r,const F& f) {
    const double a=f(l),b=f(r);
    if (std::abs(a)<1e-14) return l;
    if (std::abs(b)<1e-14) return r;
    if (!(a*b<0)) refuse("worm: zero crossing not enclosed");
    for (int i=0;i<54;++i) {
        const double t=.5*(l+r);
        if (t==l || t==r) break;
        if ((f(t)<0)==(a<0)) l=t; else r=t;
    }
    return .5*(l+r);
}

// Screw axis along x through (x0,y0,z0), workpiece axis along z. In the thread |x-x0-theta| modulo 2π is bounded by
// half the thread width. Write alpha for the azimuth in the frame of the worm axis and phi for the azimuth on the
// workpiece. Because the rotation angle is n*(alpha-phi), the motion on a circle (rho,z) cuts out exactly the range of
// x-x0-theta+n*alpha ± that width in n*phi.
struct Worm {
    dv::System s;
    int n;
    double L,x0,y0,z0,xl,xr,R,k,H,T,ri,ro,floor,zi,zo;
    double tip() const {return PI/2-T*H;}
    double roof(double r) const {return zi+(zo-zi)*(r-ri)/(ro-ri);}
    V3 point(int i,double r,double phase,double z) const {
        const double a=(2*PI*i+phase-x0)/n;
        return s.back(L*V3{r*dmath::cos(a),r*dmath::sin(a),z});
    }
    Surface lateral(double r) const {return cylinder(s.p,s.a,r*L);}
};

Worm read(const Json& o) {
    const auto* op=o.field("bewerking");
    const auto* w=o.field("werkstuk");
    if (!op || op->s!="verschil" || !w || !is_kind(*w,"omw") || (*w)[3].size()!=4)
        refuse("worm: difference with a solid of revolution with a four-sided profile expected");
    const auto& t=*o.field("gereedschap");
    const auto& b=*o.field("beweging");
    const double L=t.size()>7?t[7].num():1.;
    const auto ex=unit(t[1][1].v3()),ez=unit((*w)[2].v3());
    const dv::System s{(*w)[1].v3(),ex,cross(ez,ex),ez};
    if (!(L>0 && std::abs(dot(ex,ez))<1e-12 && norm(ex-unit(b[3][1].v3()))<1e-12 &&
          norm(ez-unit(b[4][1].v3()))<1e-12 &&
          norm(cross(ex,b[3][0].v3()-t[1][0].v3()))<1e-10*L &&
          norm(cross(ez,b[4][0].v3()-s.p))<1e-10*L && b.size()==5))
        refuse("worm: the two rotation axes must be perpendicular to each other and along the axes of the solids");
    const double ratio=-b[3][2].num()/b[4][2].num();
    if (!(ratio>=2 && ratio<=256 && std::abs(ratio-std::round(ratio))<1e-12 &&
          std::abs(b[4][2].num()*(b[2].num()-b[1].num()))>=360-1e-10))
        refuse("worm: whole cycle with an integer gear ratio required");
    const auto& p=(*w)[3];
    if (p[0][0].num()!=p[1][0].num() || p[1][1].num()!=p[2][1].num() || p[0][1].num()!=p[3][1].num())
        refuse("worm: flat bottom with cylindrical edges expected");
    const auto c=(1/L)*s.to(t[1][0].v3());
    const double k=dmath::tan(PI*t[4].num()/180);
    Worm d{s,int(std::round(ratio)),L,c[0],c[1],c[2],c[0]+t[2][0].num()/L,c[0]+t[2][1].num()/L,
           t[3].num()/L-k*c[0],k,t[5].num()/L,dmath::tan(PI*t[6].num()/180),p[0][1].num()/L,
           p[1][1].num()/L,p[0][0].num()/L,p[3][0].num()/L,p[2][0].num()/L};
    if (!(d.ri>=0 && d.ro>d.ri && d.floor<std::min(d.zi,d.zo) && d.H>0 &&
          d.k>=0 && d.R+d.k*d.xl>d.H && d.tip()>0 && d.T>0))
        refuse("worm: invalid sizes");
    return d;
}

// Worm along the cylindrical outer edge. Only the arc part y>=a on the circle rho falls inside the thread. The phase
// bound lies on the crest edge y=a or on a flank where the derivative with respect to alpha is zero.
struct Wheel {
    Worm d;
    double foot(double z) const {
        const double r=d.R+d.H;
        return d.y0-std::sqrt(r*r-z*z);
    }
    double touch(double y,double z) const {
        const double v=d.y0-y,r=dmath::hypot(v,z);
        return (y-d.n)/(d.T*v/r+z/(r*r));
    }
    void validation() const {
        const double Z=std::max(d.z0-d.floor,d.zo-d.z0);
        if (!(d.k==0 && d.zi==d.zo && d.y0-d.ro>d.R-d.H && Z<d.R+d.H &&
              foot(0)>d.ri && foot(Z)<d.n && d.n<d.ro))
            refuse("worm: crest or core breaks through the disk");
        const double xmax=std::sqrt(d.ro*d.ro-foot(0)*foot(0));
        if (!(d.xl< -xmax && d.xr>xmax)) refuse("worm: end face inside the disk");
        // D=y-n-C*x. At D=0 rho(y) must be strictly increasing: then there is at most one contact point per rho.
        // Isolate at the same time the lower bound of y*C²+y-n, so that the phase on the crest piece increases.
        constexpr int N=64;
        for (int j=0;j<N;++j) {
            const double l=Z*(2.*j/N-1),h=l+2*Z/N;
            const double zmin=std::max({0.,l,-h}),zmax=std::max(-l,h),a=foot(zmin);
            for (int i=0;i<N;++i) {
                const double p=a+(d.ro-a)*i/N,q=p+(d.ro-a)/N,v=d.y0-q;
                const double r=dmath::hypot(v,zmin),s=dmath::hypot(d.y0-p,zmax);
                const double C=d.T*v/s+l/(l<0?r*r:s*s);
                const double X=std::max(std::abs(p-d.n),std::abs(q-d.n))/C;
                const double E=2*X*X*std::max(0.,h)*(d.y0-p)/(r*r*r*r);
                if (!(C>0 && p*C*C+p>d.n && p*C>std::max(0.,d.n-p)/C+E))
                    refuse("worm: double contact on the disk edge possible");
                const double phase=X*std::max(std::abs(1-d.n/p),std::abs(1-d.n/q))+
                    d.n*dmath::pow(X/p,3)/3+dmath::atan(std::max(0.,h)/v)+PI/2-d.T*(r-d.R);
                if (!(phase<PI)) refuse("worm: tooth faces of the disk can intersect each other");
            }
        }
    }
    V2 flank(double z,int sense,bool tip,double u) const {
        z*=sense;
        const double a=foot(z);
        double x,y;
        if (tip) {y=a; x=u*touch(a,z);}
        else {
            const double end=root(a,d.ro,[&](double v){return dmath::hypot(v,touch(v,z))-d.ro;});
            y=a+(end-a)*u;
            x=touch(y,z);
        }
        const double v=d.y0-y;
        const double f=x-d.n*dmath::atan2(x,y)+dmath::atan2(z,v)+PI/2-d.T*(dmath::hypot(z,v)-d.R);
        return {dmath::hypot(x,y),d.n*PI/2-PI+sense*f};
    }
};

void disk(Shell& m,Worm d) {
    const Wheel wheel{d};
    wheel.validation();
    Loop lower,upper;
    for (int i=0;i<d.n;++i) {
        auto low=[=](double v){return d.floor+v*(d.zi-d.floor);};
        auto append=[&](Field f,Surface a=Surface{}) {
            m.piece(f,a);
            lower.push_back([=](double u){return f(u,0);});
            upper.push_back([=](double u){return f(u,1);});
        };
        auto side=[=](int sense,bool tip) {
            return [=](double u,double v) {
                const double z=low(v);
                auto p=wheel.flank(z-d.z0,sense,tip,sense>0?u:1-u);
                return d.point(sense>0?i:i+1,p[0],p[1],z);
            };
        };
        append([=](double u,double v) {
            const double z=low(v),a=wheel.foot(z-d.z0);
            const double f=d.n*PI/2-PI+dmath::atan2(z-d.z0,d.y0-a)+(2*u-1)*d.tip();
            return d.point(i,a,f,z);
        },torus(d.s.p+(d.L*d.z0)*d.s.a,d.s.a,d.L*d.y0,d.L*(d.R+d.H)));
        append(side(1,true));
        append(side(1,false));
        append([=](double u,double v) {
            const double z=low(v);
            const double a=wheel.flank(z-d.z0,1,false,1)[1];
            const double b=wheel.flank(z-d.z0,-1,false,1)[1]+2*PI;
            return d.point(i,d.ro,a+u*(b-a),z);
        },d.lateral(d.ro));
        append(side(-1,false));
        append(side(-1,true));
    }
    m.face(around(lower));
    m.face(upper);
}

// Worm over the ring. At fixed rho and v=z0-z the distance to the pitch cone (measured radially) is convex in y. The
// thread crest therefore cuts out an interval. The candidates for the phase bound lie on both crest edges and at
// stationary phase on the flank.
struct Crown {
    Worm d;
    double r;
    double x(double y) const {return std::sqrt((r-y)*(r+y));}
    double tip(double y) const {return d.R+d.H+d.k*x(y);}
    double vtip(double y) const {
        const double a=tip(y),b=y-d.y0;
        return std::sqrt((a-b)*(a+b));
    }
    double ytip(double v,double begin,double end) const {
        return root(begin,end,[&](double y){return dmath::hypot(y-d.y0,v)-tip(y);});
    }
    double phase(double y,double v,int sense) const {
        const double w=y-d.y0;
        return x(y)+d.n*dmath::asin(y/r)-dmath::atan2(w,v)+PI/2+
            sense*(PI/2-d.T*(dmath::hypot(w,v)-d.R-d.k*x(y)));
    }
    double derivative(double y,double v,int sense) const {
        const double w=y-d.y0,q=dmath::hypot(w,v);
        return sense*((d.n-y)/x(y)-v/(q*q))-d.T*(w/q+d.k*y/x(y));
    }
    double upper(double v,double end) const {
        return root(0,end,[&](double y){return derivative(y,v,1);});
    }
    // On the second flank the crest edge and a local extremum can alternate. Find the first decreasing zero of -phase'
    // after the foot. The two candidate phases are equal on the switching curve.
    struct Candidate {double y,gain;};
    Candidate second(double v,double a,double b) const {
        auto f=[&](double y){return derivative(y,v,-1);};
        auto df=[&](double y){
            const double w=y-d.y0,t=x(y),q=dmath::hypot(w,v);
            return ((1-d.T*d.k)*r*r-d.n*y)/(t*t*t)-(2*v*w/q+d.T*v*v)/(q*q*q);
        };
        double c=b;
        if (df(b)>0) {
            if (df(a)>=0) return {b,-1};
            c=root(a,b,df);
        }
        if (f(c)>=0) return {b,-1};
        const double y=root(a,c,f);
        return {y,phase(b,v,-1)-phase(y,v,-1)};
    }
    // Check for a competing phase outside the chosen branch too. For n<rho (n-y)/x and -(y-y0)/q decrease. Enclose the
    // derivative with the end values and the range of v/q². Only intervals with a potentially higher maximum need
    // further splitting.
    void validation(double v,int sense,double a,double b,double bound,int depth=0) const {
        const double l=a-d.y0,h=b-d.y0;
        const double q0=dmath::hypot(v,std::max({l,-h,0.})),q1=dmath::hypot(v,std::max(-l,h));
        const double p=(d.n-b)/x(b)-v/(q0*q0),q=(d.n-a)/x(a)-v/(q1*q1);
        auto flank=[&](double y){return d.T*((y-d.y0)/dmath::hypot(v,y-d.y0)+d.k*y/x(y));};
        const double low=(sense>0?p:-q)-flank(b),high=(sense>0?q:-p)-flank(a);
        if (low>=0 || high<=0) {
            if (sense*phase(low>=0?b:a,v,sense)>bound) refuse("worm: competing flank on the crest edge");
            return;
        }
        const double m=.5*(a+b);
        if (sense*phase(m,v,sense)+std::max(-low,high)*.5*(b-a)<=bound) return;
        if (depth>=40) refuse("worm: phase bound not global");
        validation(v,sense,a,m,bound,depth+1);
        validation(v,sense,m,b,bound,depth+1);
    }
};

struct Slice {
    Crown k;
    double y0,v0,yp,vp,ym,vm,vt,delta;
    explicit Slice(Crown crown):k(crown) {
        const auto& d=k.d;
        y0=root(0,d.y0,[&](double y){return (y-d.y0)*k.x(y)+d.k*y*k.tip(y);});
        v0=k.vtip(y0);
        vt=d.z0-d.roof(k.r);
        if (!(vt>0 && v0>vt && d.z0-v0>d.floor && d.T*vt>2))
            refuse("worm: incomplete section in the ring profile");
        const double left=k.ytip(vt,0,y0);
        yp=root(left,y0,[&](double y){return k.derivative(y,k.vtip(y),1);});
        vp=k.vtip(yp);
        ym=k.ytip(vp,y0,k.r);
        auto gain=[&](double v){return k.second(v,y0,k.ytip(v,y0,k.r)).gain;};
        auto opening=[&](double v) {
            const double y=k.ytip(v,y0,k.r);
            const auto other=k.second(v,y0,y);
            return k.phase(k.upper(v,y0),v,1)-k.phase(y,v,-1)+std::max(0.,other.gain)-2*PI;
        };
        delta=opening(vt);
        if (delta>0) vt=root(vt,vp,opening);
        vm=gain(vt)>0?root(vt,vp,gain):vt;
    }
    // (n*phi,z) along the two flanks of the same remaining tooth. First both crest edges, then the envelope of the
    // positive flank, if needed also the negative flank after the double contact.
    V2 trace(int piece,int sense,double t) const {
        double y,v;
        if (piece==0) {
            y=y0+t*((sense>0?yp:ym)-y0);
            v=k.vtip(y);
        } else {
            v=piece==1?vp+t*(vm-vp):vm+t*(vt-vm);
            if (sense>0) y=k.upper(v,y0);
            else {
                y=k.ytip(v,y0,k.r);
                if (piece==2) {
                    auto other=k.second(v,y0,y);
                    if (other.gain< -1e-8) refuse("worm: undecided switching curve");
                    y=other.y;
                }
            }
        }
        return {k.phase(y,v,sense)+(sense<0?2*PI:0),k.d.z0-v};
    }
    void validation() const {
        for (int j=1;j<=32;++j) {
            const double v=v0+(vt-v0)*j/32;
            const double l=k.ytip(v,0,y0),h=k.ytip(v,y0,k.r);
            const double left=v>=vp?l:k.upper(v,y0),right=v>=vm?h:k.second(v,y0,h).y;
            const double a=k.phase(left,v,1),b=k.phase(right,v,-1);
            if (!(a>b && a-b<2*PI+1e-10)) refuse("worm: cut-off tooth tip beyond the seam");
            k.validation(v,1,l,h,a+1e-10);
            k.validation(v,-1,l,h,1e-10-b);
        }
    }
};

// The profile is periodic. A cut at the same radius can be used for all teeth and for both adjacent surfaces.
struct Contact {
    Worm d;
    std::map<double,Slice> slices;
    std::map<std::tuple<double,int,int,double>,V2> cache;
    const Slice& op(double r) {return slices.try_emplace(r,Crown{d,r}).first->second;}
    V2 trace(double r,int piece,int sense,double t) {
        auto [it,created]=cache.try_emplace({r,piece,sense,t});
        if (created) it->second=op(r).trace(piece,sense,t);
        return it->second;
    }
    std::vector<double> knots() {
        if (!(d.ri>std::max(d.y0,double(d.n)) && d.y0>d.R+d.H+d.k*d.ro &&
              d.xl>=0 && d.xl<d.ri && d.xr>=d.ro &&
              d.z0>std::max(d.zi,d.zo)))
            refuse("worm: thread touches the ring at an end face or on two sides of the axis");
        std::vector<double> kn{d.ri,d.ro};
        auto bound=[&](double r) {
            const Crown k{d,r};
            const auto& s=op(r);
            return k.second(s.vt,s.y0,k.ytip(s.vt,s.y0,r)).gain;
        };
        for (int j=0;j<64;++j) {
            const double a=d.ri+(d.ro-d.ri)*j/64,b=d.ri+(d.ro-d.ri)*(j+1)/64;
            const double p=d.k*d.y0/std::sqrt(a*a-d.y0*d.y0);
            const double v=d.z0-std::max(d.roof(a),d.roof(b));
            const double w=std::sqrt(a*a-d.xl*d.xl)-d.y0;
            if (!(p<1 && v*std::sqrt(1-p*p)>d.R-d.H+d.k*std::sqrt(b*b-d.y0*d.y0) &&
                  w>0 && dmath::hypot(w,v)>d.R+d.H+d.k*d.xl))
                refuse("worm: tooth root or end reaches the ring");
            op(a).validation();
            if ((op(a).delta>0)!=(op(b).delta>0))
                kn.push_back(root(a,b,[&](double r){return op(r).delta;}));
            if ((bound(a)>0)!=(bound(b)>0)) kn.push_back(root(a,b,bound));
        }
        op(d.ro).validation();
        std::stable_sort(kn.begin(),kn.end());
        return kn;
    }
};

void ring(Shell& m,Worm d) {
    auto c=std::make_shared<Contact>();
    c->d=d;
    const auto kn=c->knots();
    for (size_t j=1;j<kn.size();++j) {
        const double a=kn[j-1],b=kn[j];
        const auto& middle=c->op((a+b)/2);
        const int last=middle.vm>middle.vt?2:1;
        const bool open=middle.delta<0;
        const auto rho=[=](double u){return u==1?b:a+(b-a)*u;};
        for (int i=0;i<d.n;++i) {
            // Bottom of the tooth space. For a cylindrical thread it is planar, for a conical thread a surface of
            // revolution.
            m.piece([=](double u,double v) {
                const double r=rho(u);
                const auto& s=c->op(r);
                return d.point(i,r,s.k.phase(s.y0,s.v0,1)+(v-1)*2*d.tip(),d.z0-s.v0);
            },d.k==0?flat():Surface{});
            for (int piece=0;piece<=last;++piece) for (int sense:{1,-1}) {
                m.piece([=](double u,double v){
                    const double r=rho(u);
                    const auto p=c->trace(r,piece,sense,v);
                    return d.point(i,r,p[0],p[1]);
                },{},sense<0);
            }
            if (open) {
                auto roof=d.zi==d.zo?flat():cone(d.s.p+(d.L*d.zi)*d.s.a,d.s.a,d.L*d.ri,
                                                dmath::atan((d.ro-d.ri)/(d.zo-d.zi)));
                m.piece([=](double u,double v) {
                    const double r=rho(u);
                    const auto p=c->trace(r,last,1,1),q=c->trace(r,last,-1,1);
                    return d.point(i,r,p[0]+(q[0]-p[0])*v,d.roof(r));
                },roof);
            }
        }
    }
    Loop edge[2];
    for (int outer=0;outer<2;++outer) {
        const double r=outer?d.ro:d.ri;
        const auto& s=c->op(r);
        const double foot=d.z0-s.v0,angle=s.k.phase(s.y0,s.v0,1);
        const int last=s.vm>s.vt?2:1;
        for (int i=0;i<d.n;++i) {
            // Cylindrical edge below the tooth root and between both flanks. Along the height the strips join each
            // other.
            for (int tooth=0;tooth<2;++tooth) {
                const double a=tooth?angle:angle-2*d.tip(),b=tooth?angle-2*d.tip()+2*PI:angle;
                auto field=[=](double u,double v) {
                    return d.point(i,r,a+(b-a)*u,d.floor+(foot-d.floor)*v);
                };
                m.piece(field,d.lateral(r),!outer);
                edge[outer].push_back([=](double t){return field(t,0);});
            }
            for (int piece=0;piece<=last;++piece) {
                m.piece([=](double u,double v){
                    const auto a=c->trace(r,piece,1,v),b=c->trace(r,piece,-1,v);
                    return d.point(i,r,a[0]+(b[0]-a[0])*u,a[1]+(b[1]-a[1])*u);
                },d.lateral(r),!outer);
            }
        }
    }
    m.face(around(edge[1]),{edge[0]});
}
}

void worm(Shell& m,const Json& o) {
    const auto d=read(o);
    if (d.ri==0) disk(m,d);
    else ring(m,d);
}
}
