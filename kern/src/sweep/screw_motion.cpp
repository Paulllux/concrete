// Screw motion of a solid. In the axis frame (r,z-h*phi) stays fixed along a track with rise h per radian. On a
// cylinder r=constant the extremes lie on an edge or on n.v=0. The kernel follows those curves in their own parameter
// (also at a vertical tangent in the r,z plane).
#include "sweep/sweep_body.h"
#include "sweep/swept_screw_curves.h"
#include <set>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using dv::System;
using dv::angle_round;

struct Gang {
    System s;
    Motion b;
    double h;
    double rise(double a) const {
        const double n=a/(2*PI);
        return n*(b.pitch+n*b.grow);
    }
    double rotation_angle(double dz) const {
        if (b.grow==0) return dz/h;
        const double d=b.pitch*b.pitch+4*b.grow*dz;
        if (d<=0) refuse("screw: non-monotone rise");
        return 4*PI*dz/(b.pitch+instr::sqrt(d));
    }
    V3 pole(double r,double a,double z) const {const auto t=dmath::sincos(a);return s.back({r*t.c,r*t.s,z});}
    V3 op(V3 p,double a,double z) const {
        const auto [d,c]=dmath::sincos(a);
        return s.back({c*p[0]-d*p[1],d*p[0]+c*p[1],z});
    }
    Surface lateral(double r) const {return cylinder(s.p,s.a,r);}
};

struct Profile {
    // From the smallest radius outward, bottom and top in z-h*phi.
    Loop lower,upper;
    double inner=0,outer=0,reference=0;
};

// Split only at transitions between generatrices. An extremum of an invisible contact curve needs no extra face in the
// shell.
Loop contact(const Shadow& sch,double a,double b,int sense,bool spline) {
    std::vector<Envelope> branches;
    for (auto e:sch.envelope(a,b,sense)) {
        if (!branches.empty() && branches.back().s==e.s) branches.back().q1=e.q1;
        else branches.push_back(e);
    }
    Loop out;
    for (auto e:branches) {
        const auto& piece=sch.S[e.s];
        const auto f=sch.K[piece.k].f;
        auto parameter=[&](double q) {
            if (instr::abs(q-piece.r0)<1e-13*b) return piece.s0;
            if (instr::abs(q-piece.r1)<1e-13*b) return piece.s1;
            return sch.sigma(piece,q);
        };
        const double x=parameter(e.q0),y=parameter(e.q1);
        std::vector<double> kn{x};
        if (spline) {
            for (double t=std::floor(std::min(x,y))+1;t<std::max(x,y);t+=1)
                if (std::min(instr::abs(x-t),instr::abs(y-t))>1e-12) kn.push_back(t);
            if (x>y) std::reverse(kn.begin()+1,kn.end());
        }
        kn.push_back(y);
        for (size_t j=1;j<kn.size();++j) {
            const double l=kn[j-1],r=kn[j];
            out.push_back([=](double u){V3 p,d; f(l+(r-l)*u,p,d); return p;});
        }
    }
    if (out.empty()) refuse("screw: incomplete envelope");
    return out;
}

Profile envelope_curve(const std::vector<swept10::Curve>& curves,double h,double R,bool spline) {
    const auto branches=pieces(curves);
    if (branches.empty()) refuse("screw: no regular characteristics");
    double a=1e300,b=0,hm=0;
    for (auto& t:branches) {
        b=std::max({b,t.r0,t.r1});
        if (std::min(t.r0,t.r1)>=a) continue;
        a=std::min(t.r0,t.r1);
        V3 p,d;
        curves[t.k].f(t.r0<t.r1?t.s0:t.s1,p,d);
        hm=dmath::atan2(p[1],p[0]);
    }
    b=std::min(b,R);
    if (!(a>1e-9*R && b>a+1e-9*R)) refuse("screw: tangent on the axis or outside the workpiece");
    const Shadow sch{curves,branches,h,hm};
    return {contact(sch,a,b,-1,spline),contact(sch,a,b,1,spline),a,b,hm};
}

// For a right prism the height on every intersecting circle is free between the lids. So the two extreme angles on the
// polygon, each on a different lid, suffice. Also valid for a variable rise.
Profile prism_profile(const dv::Shape& t,double R,double angle_span) {
    const auto Q=t.polygon((t.zlo+t.zhi)/2,0);
    if (Q.size()<3) refuse("screw: prism without a cross section");
    const size_t n=Q.size();
    int minima=0;
    for (size_t i=0;i<n;++i) {
        const auto p=Q[i].p, e=dv::min2(Q[(i+1)%n].p,p), d=dv::min2(p,Q[(i+n-1)%n].p);
        if (dmath::hypot(Q[i].dp[0],Q[i].dp[1])>1e-11) refuse("screw: oblique prism");
        if (dv::in2(p,d)<=0 && dv::in2(p,e)>=0 && dmath::hypot(p[0],p[1])<R) ++minima;
        const double l=dv::in2(e,e), u=-dv::in2(p,e)/l;
        if (u>0 && u<1 && instr::abs(dv::kr(p,e))<R*instr::sqrt(l)) ++minima;
    }
    const auto rho=dv::rho_polygon(Q);
    const double a=rho.a,hm=dmath::atan2(rho.pa[1],rho.pa[0]);
    if (minima!=1 || !(a>1e-9*R && a<R && rho.b>R))
        refuse("screw: no single prism section up to the lateral face of the bar");
    if (angle_span>=2*PI) refuse("screw: turns overlap down to the bottom");
    auto side=[&](double b,int sense) {
        Loop l;
        for (auto k:dv::branches_angle(Q,a,b,hm,sense)) {
            const auto p=Q[k.ie].p, e=dv::min2(Q[(k.ie+1)%n].p,p);
            auto op=[&](double u){return V3{p[0]+u*e[0],p[1]+u*e[1],sense>0?t.zlo:t.zhi};};
            const V3 x=op(k.t0),y=op(k.t1);
            if (norm(y-x)>1e-11*R) l.push_back(line(x,y));
        }
        if (l.empty()) refuse("screw: no cutting tool edge");
        return l;
    };
    auto angle=[&](double r,int sign) {
        double v; int i,sg;
        if (!dv::extreme_angle(Q,r,hm,sign,v,i,sg)) refuse("screw: missing angle bound");
        return v;
    };
    // On every edge the angle is monotone. Where adjacent turns meet, cut at their first common helix.
    double wide=angle_span;
    bool monotone=true;
    for (int sense:{1,-1}) {
        double extreme=0;
        for (auto& f:side(R,sense)) {
            auto v=[=](V3 p){return sense*(angle_round({p[0],p[1]},hm)-hm);};
            extreme=std::max({extreme,v(f(0)),v(f(1))});
            if (v(f(1))<v(f(0))-1e-12) monotone=false;
        }
        wide+=extreme;
    }
    double b=R;
    if (wide>=2*PI) {
        if (!monotone) refuse("screw: several possible crest radii");
        double lo=a,hi=R;
        for (int i=0;i<60;++i) {
            const double m=(lo+hi)/2;
            (angle_span+angle(m,1)-angle(m,-1)<2*PI?lo:hi)=m;
        }
        b=(lo+hi)/2;
    }
    return {side(b,1),side(b,-1),a,b,hm};
}

// Close a series of equally spaced horizontal sections with the matching lateral pieces. Truncated tracks can shrink
// to one point on either end face.
struct Band {
    Field f; // parameters along the section and absolute z
    Surface d;
};
using Perimeter=std::vector<Band>;
Loop section(const Perimeter& c,double z,double scale) {
    Loop out;
    for (const auto& band:c) {
        auto f=band.f;
        if (norm(f(1,z)-f(0,z))>1e-10*scale) out.push_back([=](double u){return f(u,z);});
    }
    return out;
}
void laterals(Shell& m,const Perimeter& c,double low,double high,double angle,bool times=false) {
    if (!(high>low && angle>=0 && angle<=512*PI)) refuse("screw: invalid length or too many turns");
    const int n=std::max(1,int(std::ceil(angle/(8*PI)-1e-12)));
    for (int j=0;j<n;++j) {
        const double a=low+(high-low)*j/n,b=low+(high-low)*(j+1)/n;
        for (const auto& band:c) {
            auto f=band.f;
            m.piece([=](double u,double v){return f(u,a+(b-a)*v);},band.d,times);
        }
    }
}

void through_bar(Shell& m,Gang g,const Profile& p,double low,double high,double stop,double top) {
    const double hm=p.reference;
    auto angle=[=](V3 x,double z) {
        return angle_round({x[0],x[1]},hm)+std::min(g.b.until,g.rotation_angle(z-x[2]));
    };
    Perimeter c;
    auto arc=[&](V3 x,V3 y,double r,bool outer) {
        auto span=[=](double z){return angle(y,z)-angle(x,z)+(outer?2*PI:0);};
        if (span(low)<-1e-9) refuse("screw: self-intersecting channel wall");
        const double da=std::max(span(low),span(top));
        if (da<1e-10) return;
        const int n=std::max(1,int(std::ceil(da/PI)));
        for (int i=0;i<n;++i)
            c.push_back({[=](double u,double z){
                return g.pole(r,angle(x,z)+(u+i)/n*span(z),z);
            },g.lateral(r)});
    };
    auto wall=[&](Curve k) {
        c.push_back({[=](double u,double z){
            const auto x=k(u);
            return g.op(x,std::min(g.b.until,g.rotation_angle(z-x[2])),z);
        },{}});
    };
    arc(p.upper.front()(0),p.lower.front()(0),p.inner,false);
    for (auto& k:p.lower) wall(k);
    const size_t before=c.size();
    arc(p.lower.back()(1),p.upper.back()(1),p.outer,true);
    const size_t after=c.size();
    for (auto& k:around(p.upper)) wall(k);
    m.face(around(section(c,low,p.outer)));
    const double zref=p.upper.front()(0)[2];
    auto span=[=](double a,double b) {return g.rotation_angle(b-zref)-g.rotation_angle(a-zref);};
    if (stop>low) laterals(m,c,low,std::min(stop,top),span(low,std::min(stop,top)));
    if (stop<top) {
        if (stop<=low || top>=high) refuse("screw: incomplete end position in the bar");
        for (size_t i=1;i<before;++i) c[i].d=flat();
        laterals(m,c,stop,top,span(stop,top));
    }
    if (top==high) m.face(section(c,high,p.outer));
    else {
        // The disk above the end position is whole. Only the cut-out part of the circle is bounded again on the lower
        // side.
        Perimeter full(c.begin()+before,c.begin()+after),cap(c.begin()+after,c.end());
        cap.insert(cap.end(),c.begin(),c.begin()+before);
        const double a=angle(p.upper.back()(1),top), b=angle(p.lower.back()(1),top);
        if (!(b>a && b-a<PI)) refuse("screw: end cut too wide");
        const double r=p.outer;
        full.push_back({[=](double u,double){return g.pole(r,a+(b-a)*u,top);},g.lateral(r)});
        cap.push_back({[=](double u,double){return g.pole(r,b+(a-b)*u,top);},g.lateral(r)});
        m.face(section(cap,top,r));
        for (auto& band:full) {
            const auto f=band.f;
            band.f=[=](double u,double z){return f(u,top)+(z-top)*g.s.a;};
        }
        laterals(m,full,top,high,0);
        m.face(section(full,high,r));
    }
}

// Enclosed radial prism. The extreme radius lies at two vertices. Above the outermost side wall two separate arcs on
// the same circle therefore remain at first. The two positions of the wall intersect on the bisector until their
// intersection point reaches the vertices.
void enclosed(Shell& m,Gang g,const Box& box,double R,double low,double high) {
    const auto axis=g.s.a;
    auto radial=box.e[0];
    if (instr::abs(dot(radial,axis))>1e-11 || norm(box.e[2]-axis)>1e-11 ||
        g.b.grow || g.b.runout) refuse("screw: cavity requires a radial prism with constant pitch");
    g.s.u=radial;
    g.s.v=cross(axis,radial);
    const auto o=g.s.to(box.o);
    const double a=o[0]+box.lo[0],b=o[0]+box.hi[0],c=o[1]+box.hi[1];
    const double p=o[2]+box.lo[2],q=o[2]+box.hi[2],h=g.h;
    const double r=dmath::hypot(b,c),gamma=dmath::atan2(c,b),d=(q-p)/h,T=g.b.until-g.b.from;
    if (!(a>0 && c>0 && r<R && instr::abs(c+o[1]+box.lo[1])<1e-11*R &&
          T>d && d>2*gamma && d+2*dmath::atan2(c,a)<2*PI-1e-9))
        refuse("screw: no separate turns with a closed outer wall");
    const double z0=p+h*g.b.from,z1=q+h*g.b.until;
    if (!(low<z0 && z1<high)) refuse("screw: cavity touches an end face");

    Perimeter full;
    for (int i=0;i<2;++i) full.push_back({[=](double u,double z){
        return g.pole(R,PI*(u+i),z);
    },g.lateral(R)});
    laterals(m,full,low,high,0);
    m.face(around(section(full,low,R)));
    m.face(section(full,high,R));
    m.part=-1;

    const auto left=[=](double z){return std::max(g.b.from,(z-q)/h);};
    const auto right=[=](double z){return std::min(g.b.until,(z-p)/h);};
    const double start=q+h*g.b.from,stop=p+h*g.b.until;
    const std::vector<double> kn{z0,z0+2*h*gamma,start,stop,z1-2*h*gamma,z1};
    for (size_t j=1;j<kn.size();++j) {
        const double l=kn[j-1],s=kn[j],mid=(l+s)/2;
        const bool open=right(mid)-left(mid)<2*gamma;
        const Surface dl=l<start?flat():Surface{},dr=s>stop?flat():Surface{};
        Perimeter loop;
        auto width=[=](double z) {return (right(z)-left(z))*(open?1.:0.5)+(open?0.:gamma);};
        loop.push_back({[=](double u,double z){return g.op({a,-c*u,0},left(z),z);},dl});
        loop.push_back({[=](double u,double z){return g.op({a+(b-a)*u,-c,0},left(z),z);},dl});
        loop.push_back({[=](double u,double z){
            return g.pole(r,left(z)-gamma+u*width(z),z);
        },g.lateral(r)});
        if (open) {
            auto y=[=](double z){return b*dmath::tan((right(z)-left(z))/2);};
            loop.push_back({[=](double u,double z){return g.op({b,-c+(c-y(z))*u,0},right(z),z);},dr});
            loop.push_back({[=](double u,double z){return g.op({b,c-(c-y(z))*(1-u),0},left(z),z);},dl});
        }
        loop.push_back({[=](double u,double z){
            return g.pole(r,right(z)+gamma-(1-u)*width(z),z);
        },g.lateral(r)});
        loop.push_back({[=](double u,double z){return g.op({b-(b-a)*u,c,0},right(z),z);},dr});
        loop.push_back({[=](double u,double z){return g.op({a,c*(1-u),0},right(z),z);},dr});
        loop.push_back({[=](double u,double z){
            return g.pole(a,(1-u)*right(z)+u*left(z),z);
        },g.lateral(a)});
        laterals(m,loop,l,s,(s-l)/h,true);
        if (l==z0) m.face(section(loop,l,R));
        if (s==z1) m.face(around(section(loop,s,R)));
    }
    m.part=0;
}

void bar(Shell& m,Gang g,const Json& tool,const Json& work) {
    const V3 x=g.s.to(work[1].v3()),y=g.s.to(work[2].v3());
    const double R=work[3].num(),low=std::min(x[2],y[2]),high=std::max(x[2],y[2]);
    if (!(R>0 && high>low && dmath::hypot(x[0],x[1])<1e-11*R && dmath::hypot(y[0],y[1])<1e-11*R))
        refuse("screw: bar not on the axis");
    const double start=g.rise(g.b.from),end=g.rise(g.b.until);
    if (is_kind(tool,"cuboid") || is_kind(tool,"polyhedron")) {
        const auto t=dv::read_shape(tool,g.s);
        for (double z:t->kink) if (z>t->zlo+1e-10*R && z<t->zhi-1e-10*R)
            refuse("screw: changing prism section");
        if (is_kind(tool,"cuboid") && t->zlo+start>low && t->zhi+end<high) {
            enclosed(m,g,read_box(tool),R,low,high);
            return;
        }
        if (!(t->zhi+start<low && t->zlo+end>low)) refuse("screw: starting face inside the bar");
        const double span=g.rotation_angle(low-t->zlo)-g.rotation_angle(low-t->zhi);
        const auto p=prism_profile(*t,R,span);
        if (p.outer<R && (g.b.grow || t->zlo+end<=high)) refuse("screw: varying crest radius");
        if (g.b.runout) {
            // Retraction along the local +x axis. Inside the bar only a radial supporting plane, so that the last
            // position covers everything.
            if (!is_kind(tool,"cuboid") || tool.size()!=3 || p.lower.size()!=1 || p.upper.size()!=1 ||
                instr::abs(p.reference)>1e-12 || read_box(tool).hi[0]<R || norm(g.s.u-V3{1,0,0})>1e-12)
                refuse("screw: retraction outside the end position");
        }
        through_bar(m,g,p,low,high,t->zlo+end,std::min(high,t->zhi+end));
    } else {
        if (g.b.grow || g.b.runout) refuse("screw: variable rise only for right prisms");
        std::string reason;
        const auto k=read_curves(tool,g.s,g.h,R,reason);
        if (!reason.empty()) refuse("screw: "+reason);
        // The projection at h=0 determines the height range inside the bar.
        const bool spline=is_kind(tool,"spline_bar");
        const auto face=envelope_curve(read_curves(tool,g.s,0,R,reason),0,R,spline);
        for (auto& l:{face.upper,face.lower}) for (auto& f:l) for (int i=0;i<=128;++i) {
            const double z=f(i/128.)[2];
            if (!(z+start<low-1e-6*R && z+end>high+1e-6*R))
                refuse("screw: incomplete pass of the tool");
        }
        const auto p=envelope_curve(k,g.h,R,spline);
        if (p.outer<R) refuse("screw: channel does not reach the outer lateral face");
        const auto branches=pieces(k);
        const Shadow sch{k,branches,g.h,p.reference};
        for (int i=0;i<=128;++i) {
            const double r=std::min(R,p.inner+(R-p.inner)*i/128);
            double a,b; size_t j;
            if (!sch.utmost(r,1,a,j) || !sch.utmost(r,-1,b,j) || a-b>=g.b.pitch*(1-1e-8))
                refuse("screw: turns touch each other for a curved tool");
        }
        through_bar(m,g,p,low,high,high,high);
    }
}

struct Sector {
    double r[2],z[2],a[2];
    double angle(double t) const {return a[0]+t*(a[1]-a[0]);}
    double height(double t) const {return z[0]+t*(z[1]-z[0]);}
};

// Angle window from circumscribed balls around both axis ends. Only a single pass leaves out the start and end
// position.
void passage(const Json& j,Gang g,Sector w) {
    if (is_kind(j,"union")) {
        for (size_t i=1;i<j.size();++i) passage(j[i],g,w);
        return;
    }
    const bool ball=is_kind(j,"sphere"),k=is_kind(j,"cone");
    if (!ball && !k && !is_kind(j,"cylinder")) refuse("screw sector: unknown angle window");
    const double r=ball?j[2].num():k?std::max(j[3].num(),j[4].num()):j[3].num();
    if (!(r>0)) refuse("screw sector: no radius range");
    for (int i=1;i<=(ball?1:2);++i) {
        const auto p=g.s.to(j[i].v3());
        const double d=dmath::hypot(p[0],p[1]),a=angle_round({p[0],p[1]},w.angle(.5)-.5*(g.b.from+g.b.until));
        if (!(d>r)) refuse("screw sector: tool around the axis");
        const double e=dmath::asin(r/d);
        if (!(a+g.b.from+e<w.a[0] && a+g.b.from-e>w.a[1]-2*PI &&
              a+g.b.until-e>w.a[1] && a+g.b.until+e<w.a[0]+2*PI))
            refuse("screw sector: end position or second pass in the workpiece");
    }
}

// A cylinder transversely through both flat caps, axis tilted tangentially. In the plane perpendicular to the tool
// axis the tangent point lies at radius (u,v) with v=m*u. n.v=0 eliminates y there.
void through_caps(Shell& model,Gang g,Sector w,V3 A,V3 B,double r) {
    if (A[2]>B[2]) std::swap(A,B);
    const auto M=.5*(A+B),n=unit(B-A);
    const double D=dmath::hypot(M[0],M[1]),c=n[2],s=(M[0]*n[1]-M[1]*n[0])/D,h=g.h;
    if (!(D>r && c>0 && instr::abs(n[0]*M[0]+n[1]*M[1])<1e-12*D))
        refuse("screw sector: cylinder axis not tilted tangentially");
    const double a=angle_round({M[0],M[1]},w.angle(.5)-.5*(g.b.from+g.b.until));
    const double q0=w.z[0]-M[2]-h*(w.a[1]-a),q1=w.z[1]-M[2]-h*(w.a[0]-a);
    const double Z=std::max(instr::abs(q0),instr::abs(q1)),X=D-r,H=instr::abs(s)*h;
    // Lower bound on the derivative with respect to m and hence an upper bound on |m|. The chord between both extremes
    // must fit too: at fixed (u,v) z-h*phi is strictly increasing along the axis.
    const double C=c*(c*D-s*h),d=C-s*s*r-H*(c+H*D/(X*X));
    if (!(d>0 && c*X>H)) refuse("screw sector: several contact curves possible");
    const double lim=instr::abs(s)*Z/d,V=r*lim,P=(V+instr::abs(s)*Z)/(c*X-H);
    if (!(Z+h*P+instr::abs(s)*V<c*norm(B-A)/2 && X>w.r[0] &&
          dmath::hypot(D+r,(V+instr::abs(s)*Z)/(c-H/X))<w.r[1]))
        refuse("screw sector: oblique cylinder does not cut freely through both caps");
    for (int i=0;i<2;++i) {
        model.part=i;
        const double sign=i?1.:-1.;
        Field wall=[=](double u,double v) {
            double l=-lim,t=lim;
            const double z=w.height(v),f=w.angle(u),q=z-M[2]-h*(f-a);
            for (int j=0;j<52;++j) {
                const double m=(l+t)/2,x=sign*r/instr::sqrt(1+m*m);
                const double psi=dmath::atan(m*(c-s*h/(D+x)));
                (m*(C-s*s*x)-s*h*psi<s*q?l:t)=m;
            }
            const double m=(l+t)/2,x=D+sign*r/instr::sqrt(1+m*m);
            return g.pole(dmath::hypot(x,m*(c*x-s*h)),f,z);
        };
        Field lateral=[=](double u,double v){return g.pole(w.r[i],w.angle(u),w.height(v));};
        model.piece(lateral,g.lateral(w.r[i]),i==0);
        model.piece(wall,{},i==1);
        const auto inner=i?wall:lateral,outer=i?lateral:wall;
        for (int j=0;j<2;++j) {
            auto between=[=](double u,double v,double t){
                return (1-t)*inner(u,v)+t*outer(u,v);
            };
            model.piece([=](double t,double u){return between(u,j,t);},flat(),j==0);
            model.piece([=](double t,double v){return between(j,v,t);},flat(),j==1);
        }
    }
    model.part=0;
}

// Subtract the sweep in the four planar boundary faces. The split sector edges and intersection curves already run
// with the material on the left.
void close(Shell& m,Loop edges,double scale) {
    std::vector<Loop> loops;
    std::vector<V3> vectors;
    while (!edges.empty()) {
        Loop l{edges.back()}; edges.pop_back();
        const auto p=l[0](0);
        while (norm(p-l.back()(1))>1e-9*scale) {
            const auto q=l.back()(1);
            const auto i=std::find_if(edges.begin(),edges.end(),[&](auto& f){return norm(q-f(0))<1e-9*scale;});
            if (i==edges.end()) refuse("screw sector: boundary face not closed");
            l.push_back(*i);
            edges.erase(i);
        }
        V3 sum{},previous{};
        for (auto& f:l) for (int i=1;i<=16;++i) {
            const auto v=f(i/16.)-p;
            sum=sum+cross(previous,v);
            previous=v;
        }
        loops.push_back(std::move(l));
        vectors.push_back(sum);
        if (norm(sum)>norm(vectors.front())) {
            std::swap(vectors.front(),vectors.back());
            std::swap(loops.front(),loops.back());
        }
    }
    if (loops.empty()) refuse("screw sector: empty boundary face");
    // An open slot can divide a lid into two separate faces.
    for (size_t j=1;j<vectors.size();++j)
        if (dot(vectors[j],vectors[0])>0) {
            if (loops.size()!=2) refuse("screw sector: holes in a divided boundary face");
            for (auto& l:loops) m.face(std::move(l));
            return;
        }
    auto outer=loops.front();
    loops.erase(loops.begin());
    m.face(std::move(outer),std::move(loops));
}

// A profile piece in the screw shadow. At every sector angle the caps bound the domain of the characteristic. The
// intersection points move along as parameter boundaries, so that a cone wall too stays one smooth piece.
using Branch=std::function<V2(double)>;
struct Clip {
    int left=-1,right=-1; // -1 full edge, 0 bottom cap, 1 top cap
    double a=0,b=1;
};
double zero(Branch const& f,double z,double a,double b) {
    if (f(a)[1]==z) return a;
    if (f(b)[1]==z) return b;
    const bool rises=f(a)[1]<z;
    for (int i=0;i<54;++i) {
        const double t=(a+b)/2;
        ((f(t)[1]<z)==rises?a:b)=t;
    }
    return (a+b)/2;
}
Clip clip(Branch const& f,double dz,Sector w) {
    Clip k;
    auto code=[=](double z){return z<w.z[0]?0:z>w.z[1]?1:-1;};
    int v=code(f(0)[1]+dz);
    bool reached=v<0;
    for (int j=1;j<=64;++j) {
        int t=code(f(j/64.)[1]+dz);
        if (t==v) continue;
        if (v>=0) {
            if (reached) refuse("screw sector: several intervals on a branch");
            k.left=v;
            k.a=zero(f,w.z[v]-dz,(j-1)/64.,j/64.);
            reached=true;
        }
        if (t>=0) {
            k.right=t;
            k.b=zero(f,w.z[t]-dz,(j-1)/64.,j/64.);
        }
        v=t;
    }
    if (!reached) k.a=k.b=0;
    return k;
}

void sector(Shell& m,Gang g,const Json& tool,const Json& work) {
    const Sector w{{work[1][0].num(),work[1][1].num()},{work[2][0].num(),work[2][1].num()},
                   {work[3][0].num()*PI/180,work[3][1].num()*PI/180}};
    if (!(w.r[0]>0 && w.r[1]>w.r[0] && w.z[1]>w.z[0] && w.a[1]>w.a[0] &&
          w.a[1]-w.a[0]<PI && !g.b.grow && !g.b.runout)) refuse("screw sector: invalid sizes or motion");
    passage(tool,g,w);
    // A ball or standing frustum cuts every concentric cylinder in one piece. This also holds for a union with a
    // common axis and a center on the cylinder axis, within both end faces.
    if (is_kind(tool,"cylinder") || is_kind(tool,"cone")) {
        const auto a=g.s.to(tool[1].v3()),b=g.s.to(tool[2].v3());
        if (dmath::hypot(b[0]-a[0],b[1]-a[1])>1e-11*norm(b-a)) {
            if (is_kind(tool,"cone")) refuse("screw sector: oblique frustum");
            through_caps(m,g,w,a,b,tool[3].num());
            return;
        }
    } else if (is_kind(tool,"union")) {
        if (tool.size()!=3) refuse("screw sector: no proof of connectedness for this union");
        const auto& ball=is_kind(tool[1],"sphere")?tool[1]:tool[2];
        const auto& cyl=is_kind(tool[1],"sphere")?tool[2]:tool[1];
        if (!is_kind(ball,"sphere") || !is_kind(cyl,"cylinder")) refuse("screw sector: parts of different kinds");
        const auto c=g.s.to(ball[1].v3()),a=g.s.to(cyl[1].v3()),b=g.s.to(cyl[2].v3());
        if (dmath::hypot(a[0]-c[0],a[1]-c[1])+dmath::hypot(b[0]-c[0],b[1]-c[1])>1e-11*w.r[1] ||
            (a[2]-c[2])*(b[2]-c[2])>0) refuse("screw sector: ball not on the standing cylinder axis");
    }
    std::string reason;
    const auto p=envelope_curve(read_curves(tool,g.s,g.h,w.r[1],reason),g.h,w.r[1],false);
    if (!(p.inner>w.r[0] && p.outer<w.r[1])) refuse("screw sector: section touches the lateral face");
    Loop side[2],cap[2];
    auto wall=[&](Branch f,Surface d) {
        const auto k0=clip(f,g.h*w.a[0],w),k1=clip(f,g.h*w.a[1],w);
        if (k0.b<=k0.a && k1.b<=k1.a && clip(f,g.h*w.angle(.5),w).b==0) return;
        if (k0.b<=k0.a || k1.b<=k1.a || k0.left!=k1.left || k0.right!=k1.right)
            refuse("screw sector: kink passes a lid inside the sector");
        Field v=[=](double u,double t){
            const double a=w.angle(t),dz=g.h*a;
            auto bound=[&](int i,double x,double y){
                if (i<0 || t==0) return x;
                if (t==1) return y;
                return zero(f,w.z[i]-dz,std::min(x,y),std::max(x,y));
            };
            const double l=bound(k0.left,k0.a,k1.a),r=bound(k0.right,k0.b,k1.b);
            const auto q=f(l+(r-l)*u);
            return g.pole(q[0],a,q[1]+dz);
        };
        m.piece(v,d);
        side[0].push_back([=](double u){return v(1-u,0);});
        side[1].push_back([=](double u){return v(u,1);});
        if (k0.left>=0) cap[k0.left].push_back([=](double t){return v(0,t);});
        if (k0.right>=0) cap[k0.right].push_back([=](double t){return v(1,1-t);});
    };
    const double hm=p.reference;
    auto shadow=[=](V3 x){return V2{dmath::hypot(x[0],x[1]),x[2]-g.h*angle_round({x[0],x[1]},hm)};};
    for (auto k:p.lower) wall([=](double u){return shadow(k(u));},{});
    for (auto k:around(p.upper)) wall([=](double u){return shadow(k(u));},{});
    for (int i=0;i<2;++i) {
        const double a=shadow(i?p.lower.back()(1):p.upper.front()(0))[1];
        const double b=shadow(i?p.upper.back()(1):p.lower.front()(0))[1];
        const double r=i?p.outer:p.inner;
        if (instr::abs(b-a)>1e-10*w.r[1])
            wall([=](double u){return V2{r,a+(b-a)*u};},g.lateral(r));
    }
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        std::vector<double> rr{w.r[0],w.r[1]};
        for (auto& f:side[i]) for (double t:{0.,1.}) {
            const V3 x=g.s.to(f(t));
            if (instr::abs(x[2]-w.z[j])<1e-10*w.r[1]) rr.push_back(dmath::hypot(x[0],x[1]));
        }
        std::stable_sort(rr.begin(),rr.end());
        if (rr.size()%2) refuse("screw sector: incomplete section on an edge");
        for (size_t k=0;k<rr.size();k+=2) {
            auto x=g.pole(rr[k],w.a[i],w.z[j]),y=g.pole(rr[k+1],w.a[i],w.z[j]);
            if (i!=j) std::swap(x,y);
            side[i].push_back(line(x,y));
            cap[j].push_back(line(y,x));
        }
    }
    for (int i=0;i<2;++i) {
        auto f=[=](double u,double v){return g.pole(w.r[i],w.angle(u),w.height(v));};
        m.piece(f,g.lateral(w.r[i]),i==0);
        for (int j=0;j<2;++j) {
            side[j].push_back([=](double v){return f(j,i==j?1-v:v);});
            cap[j].push_back([=](double u){return f(i==j?u:1-u,j);});
        }
    }
    for (int i=0;i<2;++i) {
        close(m,cap[i],w.r[1]);
        close(m,side[i],w.r[1]);
    }
}

// Convex hull. If n.v keeps its sign on every supporting plane in the whole angle window between possible passes, a
// track cuts the solid in one interval. The common boundary of the front and rear faces then consists exactly of the
// edges that move along.
void free_hull(Shell& m,Gang g,const Json& tool) {
    std::vector<V3> points;
    V3 sum{};
    for (const auto& k:tool[1].a) {
        const auto p=k.v3();
        points.push_back(p);
        const auto q=p-g.s.p;
        sum=sum+(q-dot(q,g.s.a)*g.s.a);
    }
    if (!(norm(sum)>0)) refuse("screw: hull around the axis");
    g.s.u=unit(sum);
    g.s.v=cross(g.s.a,g.s.u);
    V3 lo{1e300,1e300,1e300},hi=-1*lo;
    for (auto& p:points) {
        p=g.s.to(p);
        for (int j=0;j<3;++j) {
            lo[j]=std::min(lo[j],p[j]);
            hi[j]=std::max(hi[j],p[j]);
        }
    }
    if (!(lo[0]>0 && (hi[2]-lo[2])/g.h+dmath::atan2(hi[1],lo[0])-dmath::atan2(lo[1],lo[0])<2*PI-1e-10))
        refuse("screw: consecutive turns of the hull possibly in contact");
    // On the short circular arc in x>0 y is monotone and x is concave in y. The minimum of x therefore lies at an end.
    hi[0]=dmath::hypot(hi[0],std::max(-lo[1],hi[1]));
    Gauze base;
    hull(base,points);
    using EdgeSet=std::set<std::pair<Id,Id>>;
    struct Support {V3 n; bool before; EdgeSet edge;};
    std::vector<Support> faces;
    auto append=[](EdgeSet& r,Id i,Id j){if (!r.erase({j,i})) r.insert({i,j});};
    EdgeSet behind;
    for (auto& t:base.t) {
        const V3 a=base.p[t[0]],b=base.p[t[1]],c=base.p[t[2]];
        const auto n=unit(cross(b-a,c-a));
        auto it=std::find_if(faces.begin(),faces.end(),[&](const Support& v){return norm(v.n-n)<1e-12;});
        if (it==faces.end()) {
            const double sense=dot(n,V3{-a[1],a[0],g.h})>0?1.:-1.;
            for (double x:{lo[0],hi[0]}) for (double y:{lo[1],hi[1]})
                if (!(sense*dot(n,V3{-y,x,g.h})>1e-10*hi[0]))
                    refuse("screw: characteristic inside a supporting plane of the hull");
            faces.push_back({n,sense>0,{}});
            it=faces.end()-1;
        }
        for (int i=0;i<3;++i) {
            append(it->edge,t[i],t[(i+1)%3]);
            if (!it->before) append(behind,t[i],t[(i+1)%3]);
        }
    }
    auto orientation=[=](V3 p,double angle){return g.op(p,angle,p[2]+g.h*angle);};
    for (auto& face:faces) {
        const double a=face.before?g.b.until:g.b.from;
        auto& edge=face.edge;
        std::vector<V3> loop;
        if (edge.empty()) refuse("screw: hull without a boundary");
        Id i=edge.begin()->first;
        while (!edge.empty()) {
            auto it=edge.lower_bound({i,0});
            if (it==edge.end() || it->first!=i) refuse("screw: open hull boundary");
            loop.push_back(orientation(base.p[i],a));
            i=it->second;
            edge.erase(it);
        }
        m.face(poly(loop));
    }
    Perimeter edge;
    for (auto [i,j]:behind) {
        auto f=line(base.p[j],base.p[i]);
        edge.push_back({[=](double u,double a){return orientation(f(u),a);},{}});
    }
    laterals(m,edge,g.b.from,g.b.until,g.b.until-g.b.from);
}

// Ball on a helix. Distances in units of the track radius. Every normal circle is perpendicular to the track velocity.
// The other positions cut an arc from it where the tube passes through itself.
struct Tube {
    double r,h,L,T;
    struct Collision {
        double a,b,c;
        double margin() const {return dmath::hypot(b,c)-a;}
        double angle() const {return dmath::acos(std::clamp(-a/dmath::hypot(b,c),-1.,1.))-dmath::atan2(c,b);}
    };
    // The sign of a+b*cos(u)-c*sin(u) decides whether the normal at angle u lies outside the ball d radians further.
    // Use the limit at d=0 (curvature), also for the angle at the fold.
    Collision collision(double d) const {
        const double s=d==0?1.:dmath::sin(.5*d)/(.5*d);
        const double f=.5*s*s;
        const double g=d<1e-3?d*(1.-d*d/20)/6:(d-dmath::sin(d))/(d*d);
        return {f+.5*h*h,r*f,r*h*g/L};
    }
    // On the normal section: (f,g) is the integral of (1-t)*(cos(dt),sin(dt)), so the derivative is at most 1/6.
    void validation(double d,double sign) const {
        for (int n=16;n<=4096;n*=2) {
            double margin=1e300;
            for (int i=0;i<n;++i) margin=std::min(margin,sign*collision(d*(i+.5)/n).margin());
            if (margin>(1+r)*d/(12*n)+1e-12) return;
        }
        refuse("ball screw: transition between free lateral face and self-contact undecided");
    }
    // First double contact of two normal circles. At angular distance 2q the contact conditions and the equal
    // distances must hold together. In the middle frame y=z=0, x=-h² q/sin(q) follows. Find where the distance to
    // either center becomes the ball radius.
    double contact_time() const {
        if (r<L*L) {
            validation(std::min(T,2*r/h),-1);
            return 0;
        }
        const double b=h*h;
        auto k=[](double q){return q==0?-1.:-q/dmath::tan(q);};
        auto distance=[=](double q,double v){return 1+b*((1+b)*q*q+v*(b*v-2));};
        double l=0,u=PI;
        for (int i=0;i<60;++i) {
            const double m=.5*(l+u);
            (b*k(m)<1?l:u)=m;
        }
        // -q cot(q) increases. Before b*k=1 the second term decreases; per interval bound the first term on the right
        // and the second on the left.
        for (int i=0;i<512;++i)
            if (!(distance(l*(i+1)/512,k(l*i/512))<r*r-1e-10))
                refuse("ball screw: possible early double contact");
        u=PI;
        for (int i=0;i<60;++i) {
            const double m=.5*(l+u);
            (distance(m,k(m))<r*r?l:u)=m;
        }
        const double D=l+u;
        if (!(D>1.5*PI && D<2*PI && T>D && 2*r/h<3*PI))
            refuse("ball screw: seam between turns not simple");
        validation(D,1);
        const double a=collision(D).angle();
        if (!(a<PI/2 && instr::abs(2*r*dmath::sin(a)/L-h*D)<1e-9))
            refuse("ball screw: double contact does not lie on the first contact arc");
        // Up to D the contact angle decreases: its derivative can vanish only at a double contact. From D to 2π the
        // distance at that angle is convex. For 2π..3π sin(d)>=0 and d>D.
        return D;
    }
};

void free_sphere(Shell& m,Gang g,const Json& tool) {
    const V3 c=g.s.to(tool[1].v3());
    const double r=tool[2].num(),R=dmath::hypot(c[0],c[1]),T=g.b.until-g.b.from;
    if (!(R>0 && r>0 && T<256*PI)) refuse("ball screw: invalid radius or too many turns");
    const double h=g.h/R,L=dmath::hypot(1.,h),f0=dmath::atan2(c[1],c[0])+g.b.from;
    const Tube tube{r/R,h,L,T};
    const double D=tube.contact_time();
    const auto center=[=](double t){return g.pole(R,f0+t,c[2]+g.h*(g.b.from+t));};
    const auto angle=[=](double t){return D>0?tube.collision(std::min(t,D)).angle():PI;};
    const auto point=[=](double t,double u) {
        const auto w=dmath::sincos(u);
        const double x=R+r*w.c,z=r*w.s/L;
        return g.op({x,-h*z,0},f0+t,c[2]+g.h*(g.b.from+t)+z);
    };
    // The same knots on both sides of the double contact, so both lateral pieces share one edge in space along the
    // whole seam.
    std::vector<double> kn{0,T};
    const double step=D>0?D:2*PI;
    for (double t=step;t<T-1e-10;t+=step) {
        kn.push_back(t);
        if (D>0) kn.push_back(T-t);
    }
    std::stable_sort(kn.begin(),kn.end());
    kn.erase(std::unique(kn.begin(),kn.end(),[](double a,double b){return b-a<1e-10;}),kn.end());
    Loop cap[2];
    for (size_t j=1;j<kn.size();++j) {
        const double l=kn[j-1],s=kn[j];
        auto time=[=](double v){return l+(s-l)*v;};
        for (int i=0;i<2;++i) {
            Field f=[=](double u,double v) {
                const double t=time(u);
                return point(t,i?v*angle(T-t):(v-1)*angle(t));
            };
            m.piece(f);
            if (j==1) cap[0].push_back([=](double v){return f(0,v);});
            if (j+1==kn.size()) cap[1].push_back([=](double v){return f(1,1-v);});
            if (i==0 && s<=D+1e-10) cap[0].push_back([=](double u){return f(1-u,0);});
            if (i==1 && l>=T-D-1e-10) cap[1].push_back([=](double u){return f(u,1);});
        }
    }
    for (int i=0;i<2;++i) {
        const double t=i?T:0.,a=f0+t;
        const V3 middle=center(t);
        const V3 pole=((i?1.:-1.)/L)*((-dmath::sin(a))*g.s.u+dmath::cos(a)*g.s.v+h*g.s.a);
        for (auto& f:cap[i]) {
            V3 prior=f(0)-middle;
            for (int k=1;k<=64;++k) {
                const auto x=f(k/64.)-middle;
                if (!(dot(pole,cross(prior,x))>0)) refuse("ball screw: no star-shaped ball cap");
                prior=x;
            }
            m.piece([=](double u,double v){
                return middle+r*unit((1-v)*(f(u)-middle)+(v*r)*pole);
            },sphere(middle,r));
        }
    }
}
}

void screw(Shell& m,const Recipe& r) {
    const auto b=r.motion;
    if (!(b.pitch>0 && b.until>b.from && b.grow>=0 && b.runout>=0 && b.pitch+b.grow*b.from/PI>0))
        refuse("screw: only monotone right-handed turns");
    const Gang g{dv::system(b.p,b.axis),b,b.pitch/(2*PI)};
    if (!r.workpiece) {
        if (b.grow || b.runout) refuse("screw: free motion requires constant pitch");
        if (is_kind(*r.tool,"hull")) free_hull(m,g,*r.tool);
        else if (is_kind(*r.tool,"sphere")) free_sphere(m,g,*r.tool);
        else if (is_kind(*r.tool,"ring_sector")) free_sector(m,b,*r.tool);
        else refuse("screw: free motion only with a ball, a convex hull or a ring sector about the axis");
    }
    else if (is_kind(*r.workpiece,"cylinder")) bar(m,g,*r.tool,*r.workpiece);
    else if (is_kind(*r.workpiece,"ring_sector")) sector(m,g,*r.tool,*r.workpiece);
    else refuse("screw: workpiece must be a bar or ring sector on the screw axis");
}
}
