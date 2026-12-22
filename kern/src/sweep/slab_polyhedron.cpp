// A convex polyhedron between two parallel cutting planes. If the common center of rotation is the apex of the
// pyramid, every edge through the apex describes a fan. The contact of a side face is also a straight line through the
// apex. Visibility can then be solved in one section.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <memory>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {
V3 roll(V3 p,V3 n,double h) {
    return dmath::cos(h)*p+dmath::sin(h)*cross(n,p)+((1-dmath::cos(h))*dot(n,p))*n;
}
double direction(V2 p) {
    double h=dmath::atan2(p[1],p[0]);
    return h<-PI/2?h+2*PI:h;
}
double length(V2 p) {return dmath::hypot(p[0],p[1]);}

struct Perimeter {
    V3 O,Z,X,Y;
    double C,H,low,high,head,foot;
    V3 place(double s,V2 p) const {
        return O+(s*(C-H*p[1]))*(dmath::cos(p[0])*X+dmath::sin(p[0])*Y)+(s*(H+C*p[1]))*Z;
    }
    V2 normalize(V3 x) const {
        double a=dot(x,X),b=dot(x,Y),h=dot(x,Z),r=dmath::hypot(a,b);
        return {dmath::atan2(b,a),(C*h-H*r)/(C*r+H*h)};
    }
    // s = C rho + H z, u = C z - H rho. Both end cones keep s fixed, the other two keep u and u/s fixed.
    Surface end_face(double s) const {return cone(O+(s*H)*Z,Z,s*C,-dmath::atan(H/C));}
    Surface lateral(bool upper) const {
        double u=upper?head:foot*high;
        return cone(O+(high*H+C*u)*Z,Z,high*C-H*u,
                     upper?dmath::atan(C/H):dmath::atan((C-H*foot)/(H+C*foot)));
    }
};

struct Motion2 {
    V3 A,B;
    double k,l;
    V3 place(V3 p,double t) const {return roll(roll(p,A,k*t),B,l*t);}
    V3 speed(double t) const {return k*A+l*roll(B,A,-k*t);}
};

struct Pyramid {
    Motion2 track;
    Perimeter w;
    V3 axis;
    std::vector<V3> n;
    // A fixed point on an edge or a moving point on a face. In the co-rotating frame v=omega x p. From n.p=n.v=0 it
    // follows that p follows the projection of omega onto the tangent plane.
    V3 radius(int i,int j,double t) const {
        V3 v;
        if(j>=0) v=cross(n[i],n[j]);
        else {
            auto a=track.speed(t);
            v=a-dot(a,n[i])*n[i];
        }
        if(norm(v)<1e-12) refuse("coupled rotations: whole side face stationary");
        return (dot(v,axis)>0?1.:-1.)*unit(v);
    }
    bool candidate(int i,int j,double t) const {
        V3 p=radius(i,j,t);
        for(size_t m=0;m<n.size();++m)
            if(int(m)!=i && int(m)!=j && dot(n[m],p)>0) return false;
        V3 a=track.speed(t);
        if(j>=0) {
            V3 v=cross(a,p);
            if(dot(v,n[i])*dot(v,n[j])>0) return false;
        } else {
            // The second derivative of the plane equation at a fixed world point must be positive for an outer
            // envelope.
            V3 da=cross(a,track.k*track.A);
            if(dot(p,cross(a,cross(a,n[i]))+cross(da,n[i]))<=0) return false;
        }
        V3 x=track.place(p,t);
        auto q=w.normalize(x);
        return dot(w.X,x)>0 && q[1]>=w.foot;
    }
    // Independent enclosure test for directions in the section. Bound the pulled-back unit vector on the whole time
    // interval. Both rotations together give |q''| <= (|k|+|l|)^2.
    bool contains(V3 x,double a,double b) const {
        double t=(a+b)/2,h=(b-a)/2;
        auto q=roll(roll(x,track.B,-track.l*t),track.A,-track.k*t);
        auto dq=cross(q,track.speed(t));
        double m=(std::abs(track.k)+std::abs(track.l))*h;
        bool inner=true;
        for(auto v:n) {
            double r=dot(v,q);
            if(r>std::abs(dot(v,dq))*h+.5*m*m+1e-14) return false;
            if(r>0) inner=false;
        }
        return inner || h<1e-12 || contains(x,a,t) || contains(x,t,b);
    }
};
using Curve=std::function<V2(double)>;
struct Branch {
    double a,b;
    Curve f;
    double parameter(double h) const {
        double x=a,y=b;
        for(int i=0;i<55;++i) {
            double m=(x+y)/2;
            if(direction(f(m))<h) x=m; else y=m;
        }
        return (x+y)/2;
    }
};
void sort(std::vector<double>& v) {
    std::stable_sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end(),[](double a,double b){return b-a<1e-10;}),v.end());
}

// Divide the branches at their own time bounds and at the intersection points with the other candidates. For a
// star-shaped section only the farthest branch remains on every ray from the interior point.
std::vector<Branch> enveloping(std::shared_ptr<const Pyramid> p,double a,double b) {
    std::vector<Branch> all;
    double left=0,right=0;
    for(int i=0;i<int(p->n.size());++i) for(int j:{-1,(i+1)%int(p->n.size())}) {
        auto valid=[&](double t){return p->candidate(i,j,t);};
        auto f=[=](double t){return p->w.normalize(p->track.place(p->radius(i,j,t),t));};
        if(valid(a) || valid(b)) refuse("coupled rotations: an end position lies in the workpiece");
        double prior=a,start=a;
        bool busy=false;
        for(int k=1;k<=512;++k) {
            double t=a+(b-a)*k/512;
            if(valid(t)!=busy) {
                double x=prior,y=t;
                for(int l=0;l<55;++l) {
                    double m=(x+y)/2;
                    if(valid(m)==busy) x=m; else y=m;
                }
                if(!busy) start=y;
                else {
                    double end=x;
                    if(direction(f(start))>direction(f(end))) std::swap(start,end);
                    double angle=direction(f(start));
                    for(int l=1;l<=32;++l) {
                        auto q=f(start+(end-start)*l/32);
                        if(direction(q)<angle-1e-9) refuse("coupled rotations: non-monotone contact branch");
                        angle=direction(q);
                    }
                    all.push_back({start,end,f});
                    for(double h:{start,end}) {
                        V2 q=f(h);
                        if(std::abs(q[1]-p->w.foot)<1e-9) {
                            left=std::min(left,q[0]);
                            right=std::max(right,q[0]);
                        }
                    }
                }
                busy=!busy;
            }
            prior=t;
        }
    }
    if(!(left<0 && right>0)) refuse("coupled rotations: opening not on both sides of the projection");
    double begin=direction({right,p->w.foot}),end=direction({left,p->w.foot});
    std::vector<double> knots{begin,end};
    for(auto& t:all) for(double x:{t.a,t.b}) {
        double h=direction(t.f(x));
        if(h>begin && h<end) knots.push_back(h);
    }
    sort(knots);
    auto choose=[&](double h) {
        double r=0;
        int idx=-1;
        for(int i=0;i<int(all.size());++i) {
            auto& t=all[i];
            if(h<direction(t.f(t.a)) || h>direction(t.f(t.b))) continue;
            double v=length(t.f(t.parameter(h)));
            if(v>r) {r=v;idx=i;}
        }
        if(idx<0) refuse("coupled rotations: open branches between tangents");
        return idx;
    };
    std::vector<Branch> out;
    int last=-1;
    auto append=[&](int i,double x,double y){
        const auto& t=all[i];
        double b0=t.parameter(y);
        if(i==last) out.back().b=b0;
        else out.push_back({t.parameter(x),b0,t.f});
        last=i;
    };
    for(size_t j=1;j<knots.size();++j) {
        double x=knots[j-1],y=knots[j];
        int i=choose(x+(y-x)/64);
        double start=x;
        for(int n=1;n<32;++n) {
            double h=x+(y-x)*(n+.5)/32;
            int k=choose(h);
            if(k==i) continue;
            double l=h-(y-x)/32,r=h;
            for(int q=0;q<50;++q) {
                double m=(l+r)/2;
                if(choose(m)==i) l=m; else r=m;
            }
            append(i,start,l);
            start=l;
            i=k;
        }
        append(i,start,y);
    }
    // Check also between the found contact curve and the origin of the rays, and just outside the visible boundary. A
    // gap along the ray or a covered edge rules out this parametrization.
    auto check=[&](V2 q,double f,bool inner) {
        auto x=unit(p->w.place(1,{q[0]*f,q[1]*f})-p->w.O);
        if(p->contains(x,a,b)!=inner)
            refuse("coupled rotations: visibility test of the star-shaped section failed");
    };
    for(auto& t:out) for(int i=0;i<24;++i) {
        auto q=t.f(t.a+(t.b-t.a)*(i+.5)/24);
        for(double f:{0.,.25,.5,.75,.99,1.-1e-7}) check(q,f,true);
        check(q,1.+1e-7,false);
    }
    for(int i=0;i<32;++i) {
        V2 q{left+(right-left)*(i+.5)/32,p->w.foot};
        for(double f:{.25,.5,.75,1.}) check(q,f,true);
    }
    return out;
}

// Cut the meridian bands at both cones. Pass on every intersection curve only once: the curved recess is one loop per
// end cone. Keep the azimuth of a wide periodic face within half a turn.
void close(Shell& s,Perimeter w,const std::vector<Branch>& branches) {
    if(branches.empty()) refuse("coupled rotations: no section left");
    double wide=0,high=0;
    for(auto& t:branches) for(int j=0;j<=32;++j) {
        auto p=t.f(t.a+(t.b-t.a)*j/32);
        wide=std::max(wide,std::abs(p[0]));
        high=std::max(high,p[1]);
    }
    if(!(high<w.head/w.high && wide<PI/4))
        refuse("coupled rotations: section too wide or inner cone touched");
    double d=wide*1.25;
    double left=branches.back().f(branches.back().b)[0],right=branches.front().f(branches.front().a)[0];
    Loop slice[2];
    for(auto& t:branches) {
        auto face=[=](double u,double v) {
            double r=w.low+v*(w.high-w.low);
            return w.place(r,t.f(t.a+(t.b-t.a)*u));
        };
        s.piece(face,{},true);
        for(int i:{0,1}) slice[i].push_back([=](double u){return face(u,i);});
    }
    for(int i:{0,1}) {
        double r=i?w.high:w.low,H=w.head/r;
        auto part=[=](double x,double y,double h) -> wkern::body_sweep::Curve {
            return [=](double u){return w.place(r,{x+u*(y-x),h});};
        };
        Loop loop{part(-d,left,w.foot)};
        for(auto it=slice[i].rbegin();it!=slice[i].rend();++it) loop.push_back(around(*it));
        loop.push_back(part(right,d,w.foot));
        loop.push_back(line(w.place(r,{d,w.foot}),w.place(r,{d,H})));
        loop.push_back(part(d,-d,H));
        loop.push_back(line(w.place(r,{-d,H}),w.place(r,{-d,w.foot})));
        s.trim(w.end_face(r),i!=0,i?loop:around(loop));
        for(int flank:{-1,1}) {
            auto spine=[=](double u,double v) {
                return w.place(r,{flank*(d+(PI-d)*u),w.foot+(H-w.foot)*v});
            };
            s.piece(spine,w.end_face(r),(flank<0)==(i!=0));
        }
    }
    auto lateral=[&](double x,double y,bool upper) {
        auto f=[=](double u,double z){
            double r=w.low+z*(w.high-w.low);
            return w.place(r,{x+u*(y-x),upper?w.head/r:w.foot});
        };
        s.piece(f,w.lateral(upper),upper);
    };
    for(bool upper:{false,true}) {
        lateral(-PI,-d,upper);
        lateral(d,PI,upper);
    }
    lateral(-d,d,true);
    lateral(-d,left,false);
    lateral(right,d,false);
}

} // namespace

// Trimmed lateral face of a cone with positive radius, away from the apex. The parameters are azimuth and axial
// height. The area factor R(h)/cos(angle) and the volume flux p·n/3 have the common primitive in the height J(h) = h
// (R(0) + R(h))/2. Green reduces both to the same oriented loop.
Coord cone_size(const Shell& s,const Face& v,int n,V3 origin) {
    const auto& d=v.d;
    double k=dmath::tan(d.s);
    Coord m;
    // A loop through the apex: in (azimuth, height) the boundary runs there along h = apex over the angle that the
    // rest of the loop does not turn back. That contribution is added separately.
    auto topterm=[&](const std::vector<int>& l) {
        double wind=0,ht=-d.r/k;
        for(int id:l) {
            auto& f=s.edges[std::abs(id)-1].f;
            wind+=(id>0?1:-1)*gl([&](double t) {
                double dt=std::min({1e-4,t/3,(1-t)/3});
                V3 df=(1/(12*dt))*(8*(f(t+dt)-f(t-dt))-(f(t+2*dt)-f(t-2*dt)));
                V3 q=f(t)-d.c;
                double h=dot(d.axis,q),r=d.r+k*h;
                V3 e=(1/r)*(q-h*d.axis);
                return dot(d.axis,cross(e,df))/r;
            },0,1,n);
        }
        // Direction of the last generatrix towards the apex and of the first one away from it.
        V3 ein{},eut{};
        for(size_t i=0;i<l.size();++i) {
            int id=l[i],jd=l[(i+1)%l.size()];
            auto& f=s.edges[std::abs(id)-1].f;
            auto& g=s.edges[std::abs(jd)-1].f;
            V3 x=f(id>0?1.:0.)-d.c;
            if(std::abs(d.r+k*dot(d.axis,x))>1e-9*d.r) continue;
            V3 a=f(id>0?1-1e-6:1e-6)-d.c,b=g(jd>0?1e-6:1-1e-6)-d.c;
            ein=unit(a-dot(a,d.axis)*d.axis);
            eut=unit(b-dot(b,d.axis)*d.axis);
        }
        double dphi=-wind;
        V3 inte=cross(d.axis,ein)-cross(d.axis,eut);
        double jt=ht*d.r/2;
        m.area+=(v.positive?1:-1)*(-jt*dmath::hypot(1.,k)*dphi);
        m.volume+=-jt*((d.r-k*dot(d.c-origin,d.axis))*dphi+dot(d.c-origin,inte))/3;
    };
    for(auto& l:v.loops) {
        bool top=false;
        for(int id:l) {
            auto& e=s.edges[std::abs(id)-1];
            for(V3 x:{s.points[size_t(e.a)],s.points[size_t(e.b)]})
                if(std::abs(d.r+k*dot(d.axis,x-d.c))<=1e-9*d.r) top=true;
        }
        if(top) topterm(l);
    }
    for(auto& l:v.loops) for(int id:l) {
        auto& f=s.edges[std::abs(id)-1].f;
        auto fit=[&](bool area) {
            return gl([&](double t) {
                double dt=std::min({1e-4,t/3,(1-t)/3});
                V3 df=(1/(12*dt))*(8*(f(t+dt)-f(t-dt))-(f(t+2*dt)-f(t-2*dt)));
                V3 q=f(t)-d.c;
                double h=dot(d.axis,q),r=d.r+k*h;
                if(!(r>0)) refuse("trimmed cone: boundary runs across the apex");
                V3 e=(1/r)*(q-h*d.axis);
                double j=h*(d.r+r)/2;
                double stream=area?dmath::hypot(1.,k):(d.r+dot(d.c-origin,e-k*d.axis))/3;
                return -j*dot(d.axis,cross(e,df))*stream/r;
            },0,1,n);
        };
        m.volume+=(id>0?1:-1)*fit(false);
        m.area+=((id>0)==v.positive?1:-1)*fit(true);
    }
    return m;
}

void intersecting(Shell& s,const Json& o) {
    auto t=o.field("gereedschap"),w=o.field("werkstuk"),b=o.field("beweging"),op=o.field("bewerking");
    if(!(t && w && b && (!op || op->s=="verschil") && is_kind(*t,"draai") &&
         is_kind(*w,"omw") && is_kind(*b,"draaiingen") && (*b).size()==5))
        refuse("coupled rotations: difference with a solid of revolution required");
    auto& j=(*t)[1];
    if(!is_kind(j,"piramidestomp") || !is_kind(j[4],"trapezium"))
        refuse("coupled rotations: tool must be a convex truncated pyramid");
    V3 O=j[1].v3();
    auto rotate=[&](V3 p){return roll(p,unit((*t)[2][1].v3()),(*t)[3].num()*PI/180);};
    auto p=std::make_shared<Pyramid>();
    auto& g=p->w;
    auto& r=p->track;
    r={unit((*b)[3][1].v3()),unit((*b)[4][1].v3()),(*b)[3][2].num(),(*b)[4][2].num()};
    if(norm(cross((*b)[3][0].v3()-O,r.A))>1e-10 || norm(cross((*b)[4][0].v3()-O,r.B))>1e-10)
        refuse("coupled rotations: visibility and truncations change along the generatrix for skew axes");
    if(norm(O-(*t)[2][0].v3())>1e-10 || norm(O-(*w)[1].v3())>1e-10)
        refuse("coupled rotations: apex and placement center do not coincide");
    V3 M=rotate(j[2].v3()-O),V=unit(rotate(j[3].v3()));
    p->axis=unit(M);
    V3 U=cross(V,p->axis);
    g.O=O;
    g.Z=unit((*w)[2].v3());
    if(norm(cross(g.Z,p->axis))<1e-8 || std::abs(dot(V,p->axis))>1e-10)
        refuse("coupled rotations: invalid direction of a truncation plane");
    g.Y=unit(cross(g.Z,p->axis));
    g.X=cross(g.Y,g.Z);
    auto& profile=(*w)[3];
    if(profile.size()!=4) refuse("coupled rotations: four bounding cones required");
    double c=profile[1][1].num()-profile[2][1].num(),h=profile[1][0].num()-profile[2][0].num();
    g.H=h/dmath::hypot(c,h);
    g.C=c/dmath::hypot(c,h);
    double x[4],y[4];
    for(int i=0;i<4;++i) {
        double z=profile[i][0].num(),rho=profile[i][1].num();
        if(!(rho>0)) refuse("coupled rotations: revolved profile touches the axis");
        x[i]=g.C*rho+g.H*z;
        y[i]=g.C*z-g.H*rho;
    }
    g.low=x[2];g.high=x[1];g.head=y[1];g.foot=y[0]/x[0];
    if(!(g.C>0 && g.H>0 && g.high>g.low && g.low>0 && g.head>0 && g.foot<0 && g.H+g.C*g.foot>0 &&
         std::abs(x[0]-x[1])<1e-10 && std::abs(x[2]-x[3])<1e-10 && std::abs(y[3]-g.foot*x[3])<1e-10))
        refuse("coupled rotations: revolved profile without parallel end faces");
    auto& q=j[4];
    double v=q[1].num(),u=q[2].num()/2,m=dmath::tan(q[3].num()*PI/180);
    if(!(v>0 && u>v*std::abs(m))) refuse("coupled rotations: invalid trapezoidal section");
    double a=(*b)[1].num()*PI/180,e=(*b)[2].num()*PI/180;
    if(!(a<e && a<=0 && e>=0 && (e-a)*(std::abs(r.k)+std::abs(r.l))<2*PI))
        refuse("coupled rotations: no single angle window");
    if(!(dmath::hypot(g.high,std::max(g.head,-g.foot*g.high))<j[5][1].num()))
        refuse("coupled rotations: far truncation can cut");
    std::vector<V3> angles;
    for(int i:{-1,1}) for(int l:{i,-i}) {
        auto z=M+(i*v)*V+(l*(u-i*v*m))*U;
        if(!(g.low*dot(p->axis,z)>j[5][0].num()*norm(z)))
            refuse("coupled rotations: near truncation can cut");
        angles.push_back(z);
        for(double t0:{a,e}) {
            auto f=r.place(z,t0);
            if(dot(g.X,f)<=0 || (g.C-g.foot*g.H)*dot(g.Z,f)>=(g.H+g.foot*g.C)*dot(g.X,f))
                refuse("coupled rotations: end position not entirely clear of the workpiece");
        }
    }
    for(size_t i=0;i<angles.size();++i) {
        auto n=unit(cross(angles[i],angles[(i+1)%angles.size()]));
        p->n.push_back(dot(n,M)>0?-1*n:n);
    }
    close(s,g,enveloping(p,a,e));
}
} // namespace wkern::body_sweep
