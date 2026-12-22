// Swept body under a rotation. On every circle around the axis the angle set of the tool is extended by the rotation
// interval. The boundary of the projection onto (radius, height) carries the walls, the extreme angles the end
// positions.
#include "sweep/sweep_body.h"
#include "sweep/swept_screw_curves.h"
#include <algorithm>
#include <memory>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using namespace swept10::dv;
using EdgeCurve = wkern::body_sweep::Curve;
using Profile = std::function<V2(double)>;

struct AroundAxis {
    System s;
    V3 point(double r,double z,double h) const {
        const auto t=dmath::sincos(h);
        return s.back({r*t.c,r*t.s,z});
    }
    V3 op(V2 q,double h) const {return point(q[0],q[1],h);}
    V3 rotate(V3 q,double h) const {
        const auto t=dmath::sincos(h);
        return s.back({q[0]*t.c-q[1]*t.s,q[0]*t.s+q[1]*t.c,q[2]});
    }
};
struct Window {
    double r0,r1,z0,z1,a,b;
};
double distance(V2 a,V2 b) {return dmath::hypot(a[0]-b[0],a[1]-b[1]);}
Profile straight(V2 p,V2 q) {
    return [=](double u){return V2{p[0]+u*(q[0]-p[0]),p[1]+u*(q[1]-p[1])};};
}
Profile back(Profile p) {return [=](double u){return p(1-u);};}

// Recognize the elementary meridians. All others keep their parametrization for the checked approximation of the
// surface of revolution.
struct ShapeLine {
    Profile f;
    Surface d;
};
ShapeLine shape_line(AroundAxis axis,Profile f) {
    V2 p=f(0),m=f(0.5),q=f(1),e=min2(q,p),g=min2(m,p);
    double L=distance(p,q),eps=2e-10*std::max(1.,L),det=kr(e,g);
    if(L<eps) refuse("rotation: coinciding ends of a meridian");
    if(instr::abs(det)<=eps*L) {
        bool segment=true;
        for(int i=1;i<32;++i) if(instr::abs(kr(e,min2(f(i/32.),p)))>eps*L) segment=false;
        if(segment) {
            auto h=straight(p,q);
            V3 c=axis.point(0,m[1],0);
            if(instr::abs(e[1])<=eps) return {h,flat()};
            if(instr::abs(e[0])<=eps) return {h,cylinder(c,axis.s.a,m[0])};
            return {h,cone(c,axis.s.a,m[0],dmath::atan(e[0]/e[1]))};
        }
    } else {
        const double a=in2(e,e)/(2*det),b=in2(g,g)/(2*det);
        V2 c{p[0]+a*g[1]-b*e[1],p[1]-a*g[0]+b*e[0]};
        double r=distance(p,c);
        bool arc=instr::abs(c[0])<eps || c[0]>0;
        for(int i=1;i<32 && arc;++i)
            if(instr::abs(distance(f(i/32.),c)-r)>eps) arc=false;
        if(arc) {
            double t0=dmath::atan2(p[1]-c[1],p[0]-c[0]),t1=dmath::atan2(q[1]-c[1],q[0]-c[0]);
            if(det<0 && t1<t0) t1+=2*PI;
            if(det>0 && t1>t0) t1-=2*PI;
            auto h=[=](double u) {double t=t0+(t1-t0)*u;return V2{c[0]+r*dmath::cos(t),c[1]+r*dmath::sin(t)};};
            V3 C=axis.point(0,c[1],0);
            if(instr::abs(c[0])<eps) return {h,sphere(C,r)};
            return {h,torus(C,axis.s.a,c[0],r)};
        }
    }
    return {f,{}};
}
void append(Loop& l,const Loop& b) {l.insert(l.end(),b.begin(),b.end());}

void box_wall(Shell& s,const Box& d,int open=-1,Loop hole={}) {
    for(int k=0;k<3;++k) for(int flank=0;flank<=1;++flank) {
        int i=(k+1)%3,j=(k+2)%3;
        V3 p=d.point(d.lo[0],d.lo[1],d.lo[2])+flank*d.size(k)*d.e[k];
        V3 a=d.size(i)*d.e[i],b=d.size(j)*d.e[j];
        auto l=poly({p,p+a,p+a+b,p+b});
        if(!flank) l=around(l);
        if(2*k+flank==open) s.face(l,{hole});
        else s.face(l);
    }
}

// Continuous revolution of an oriented meridian boundary. The entries and exits of the sector use the same boundary
// functions.
void revolve(Shell& s,AroundAxis axis,double a,double b,std::vector<Profile> edge,bool cavity=false) {
    bool whole=b-a>=2*PI-1e-12;
    std::vector<Loop> begin,end;
    std::vector<double> area;
    while(!edge.empty()) {
        Loop l0,l1;
        V2 start=edge.back()(0),p=start;
        double A=0;
        do {
            auto it=std::find_if(edge.begin(),edge.end(),[&](Profile f){return distance(p,f(0))<1e-8;});
            if(it==edge.end()) refuse("rotation: interrupted meridian boundary");
            auto piece=shape_line(axis,*it);
            Profile f=piece.f;
            edge.erase(it);
            p=f(1);
            for(int j=0;j<8;++j) A+=kr(f(j/8.),f((j+1)/8.));
            if(!whole) {
                l0.push_back([=](double t){return axis.op(f(t),a);});
                l1.push_back([=](double t){return axis.op(f(t),b);});
            }
            if(f(0.5)[0]>1e-9) {
                int n=(int)std::ceil((b-a)/PI);
                for(int i=0;i<n;++i) {
                    auto h=[=](double u,double v){return axis.op(f(v),a+(b-a)*((i+u)/n));};
                    s.piece(h,piece.d,cavity);
                }
            }
        } while(distance(start,p)>1e-8);
        begin.push_back(l0);
        end.push_back(around(l1));
        area.push_back(A);
    }
    if(!whole) {
        auto cap=[&](std::vector<Loop> l) {
            Loop outer;
            std::vector<Loop> holes;
            for(size_t i=0;i<l.size();++i) if(area[i]>0) {
                if(!outer.empty()) refuse("rotation: sector falls apart");
                outer=l[i];
            } else holes.push_back(l[i]);
            if(outer.empty()) refuse("rotation: no sector left");
            s.face(outer,holes);
        };
        cap(begin);
        cap(end);
    }
}

// On a strip between consecutive vertex heights every intersection point of a polyhedron with z=constant moves
// linearly. Add the heights at which a foot point leaves a side or two extreme radii swap.
void swaps(const swept10::dv::Shape& T,double z0,double z1,std::vector<double>& out) {
    double m=(z0+z1)/2;
    auto h=T.polygon(m,0);
    if(!dynamic_cast<const Polyhedron*>(&T)) return;
    auto zero=[&](double a,double b){
        if(b==0) return;
        double z=m-a/b;
        if(z>z0 && z<z1) out.push_back(z);
    };
    for(size_t i=0;i<h.size();++i) {
        auto p=h[i],q=h[(i+1)%h.size()];
        auto e=min2(q.p,p.p);
        zero(in2(p.p,e),in2(p.dp,e));
        zero(in2(q.p,e),in2(q.dp,e));
        zero(kr(p.p,e),kr(p.dp,e));
        for(size_t j=0;j<i;++j) {
            auto v=h[j];
            double a=in2(p.dp,p.dp)-in2(v.dp,v.dp),b=2*(in2(p.dp,p.p)-in2(v.dp,v.p)),c=in2(p.p,p.p)-in2(v.p,v.p);
            if(instr::abs(a)<1e-12) {
                if(instr::abs(b)>1e-12) zero(c,b);
            } else if(b*b>4*a*c) {
                double d=instr::sqrt(b*b-4*a*c);
                zero(b+d,2*a);
                zero(b-d,2*a);
            }
        }
    }
}
void orders(std::vector<double>& z) {
    std::stable_sort(z.begin(),z.end());
    z.erase(std::unique(z.begin(),z.end(),[](double a,double b){return instr::abs(a-b)<1e-9;}),z.end());
}

// All non-horizontal edges of the shadow. The section at a given height must be one interval in radius. A small circle
// inside a standing ring may cut in two arcs if the rotation covers the gap.
using ShapePtr = std::shared_ptr<const swept10::dv::Shape>;
std::vector<Profile> bounds(ShapePtr t,Window w,bool cut) {
    std::vector<double> z{w.z0,w.z1};
    for(double x:t->kink) if(w.z0<x && x<w.z1) z.push_back(x);
    for(double x:{t->zlo,t->zhi}) if(w.z0<x && x<w.z1) z.push_back(x);
    orders(z);
    auto base=z;
    for(size_t i=1;i<base.size();++i) {
        double a=base[i-1],b=base[i];
        if(a<t->zlo || b>t->zhi) continue;
        swaps(*t,a,b,z);
        if(!cut) continue;
        for(bool outer:{false,true}) for(double radius:{w.r0,w.r1}) {
            auto difference=[&](double x){
                auto r=t->rho(x,x==a?1:x==b?-1:0);
                return (outer?r.b:r.a)-radius;
            };
            double previous=a,y=difference(a);
            for(int j=1;j<=64;++j) {
                double v=j==64?b:a+(b-a)*j/64,x=difference(v);
                if((x<0)!=(y<0)) {
                    double l=previous,r=v;
                    for(int k=0;k<64;++k) {
                        double m=(l+r)/2;
                        if((difference(m)<0)==(y<0)) l=m; else r=m;
                    }
                    z.push_back((l+r)/2);
                }
                previous=v;
                y=x;
            }
        }
    }
    orders(z);
    // Per side: -1 the innermost workpiece face, 0 the near edge of the tool, 1 the far edge, 2 the outermost
    // workpiece face.
    std::vector<Profile> edge;
    struct Band {int branch; bool op; double z0,z1;};
    std::vector<Band> bands;
    using Pair=std::pair<double,double>;
    std::vector<Pair> lower;
    for(size_t i=0;i<z.size();++i) {
        std::vector<Pair> upper,following;
        if(i+1<z.size()) {
            double a=z[i],b=z[i+1];
            auto middle=t->rho((a+b)/2,0),from=t->rho(a,1),until=t->rho(b,-1);
            auto interval=[&](int k,int l) {
                auto r=[&](const Rho& x,int j){
                    return j<0?w.r0:j==2?w.r1:j==0?x.a:x.b;
                };
                upper.emplace_back(r(from,k),r(from,l));
                following.emplace_back(r(until,k),r(until,l));
                for(int j:{k,l}) {
                    bool op=j==l;
                    auto p=std::find_if(bands.rbegin(),bands.rend(),[&](const Band& v){
                        return v.branch==j && v.op==op && v.z1==a;
                    });
                    if(p!=bands.rend() && (j<0 || j==2)) p->z1=b;
                    else bands.push_back({j,op,a,b});
                }
            };
            if(!cut) {
                if(!middle.empty) interval(0,1);
            } else if(middle.empty || middle.b<=w.r0 || middle.a>=w.r1) interval(-1,2);
            else {
                if(middle.a>w.r0) interval(-1,0);
                if(middle.b<w.r1) interval(1,2);
            }
        }
        // Horizontal bounding is the difference of both one-sided limits.
        std::vector<double> radius;
        for(auto& list:{upper,lower}) for(auto x:list) {
            radius.push_back(x.first);
            radius.push_back(x.second);
        }
        orders(radius);
        for(size_t k=1;k<radius.size();++k) {
            double x=radius[k-1],y=radius[k];
            auto in=[&](const std::vector<Pair>& list){
                for(auto v:list) if(v.first<(x+y)/2 && (x+y)/2<v.second) return true;
                return false;
            };
            if(in(upper)!=in(lower)) {
                if(in(lower)) std::swap(x,y);
                edge.push_back(straight({x,z[i]},{y,z[i]}));
            }
        }
        lower=following;
    }
    for(auto b:bands) {
        Profile f=[=](double u) {
            double x=b.z0+(b.z1-b.z0)*u;
            if(b.branch<0 || b.branch==2) return V2{b.branch<0?w.r0:w.r1,x};
            auto h=t->rho(x,u==0?1:u==1?-1:0);
            return V2{b.branch?h.b:h.a,x};
        };
        edge.push_back(b.op?f:back(f));
    }
    // Join collinear pieces carried by the same surface.
    bool more=true;
    while(more) {
        more=false;
        for(size_t i=0;i<edge.size() && !more;++i) for(size_t j=0;j<edge.size();++j)
            if(i!=j && distance(edge[i](1),edge[j](0))<1e-8) {
                V2 p=edge[i](0),q=edge[j](1),d=min2(q,p);
                if(distance(p,q)<1e-9) continue;
                bool ok=true;
                for(size_t k:{i,j}) for(int n=0;n<9;++n)
                    if(instr::abs(kr(d,min2(edge[k](n/8.),p)))>1e-10*distance(p,q)) ok=false;
                if(!ok) continue;
                edge[i]=straight(p,q);
                edge.erase(edge.begin()+std::ptrdiff_t(j));
                more=true;
                break;
            }
    }
    return edge;
}


// Partial revolution without wrap-around. The arc on every circle is bounded by the front and rear branches of the
// section. For a plunge the entry of the workpiece replaces the rear branch.
struct End {
    double inner,outer; // angles of both tangent points
    std::vector<std::pair<Field,Surface>> cap; // u from inside to outside, v from bottom to top
};
End end_position(const swept10::dv::Shape& t,AroundAxis axis,Profile profile,double h,bool before,double middle) {
    auto st=dynamic_cast<const Upright*>(&t);
    auto hs=dynamic_cast<const HalfUpright*>(&t);
    if(st || hs) {
        V2 c=st?st->c:hs->c;
        double D=st?st->D:hs->D;
        double phi=h+angle_round(c,middle);
        if(hs && (kr(c,hs->n)>0)==before) {
            double r=hs->r;
            auto f=[=](double u,double v) {return axis.point(D+(2*u-1)*r,profile(v)[1],phi);};
            return {phi,phi,{{f,flat()}}};
        }
        AroundAxis place=axis;
        place.s.p=axis.point(D,0,phi);
        Profile radial=[=](double v){V2 q=profile(v);return V2{q[0]-D,q[1]};};
        auto d=shape_line(place,radial).d;
        auto f=[=](double u,double v){
            auto q=radial(v);
            return place.point(q[0],q[1],phi+(before?1:-1)*PI*(1-u));
        };
        return {phi,phi,{{f,d}}};
    }
    auto z0=profile(0)[1],z1=profile(1)[1];
    auto p=t.polygon((z0+z1)/2,0);
    if(p.empty() || !dynamic_cast<const Polyhedron*>(&t))
        refuse("partial revolution: outline of the end position unknown for this tool");
    for(auto& q:p) if(in2(q.dp,q.dp)>1e-20) refuse("partial revolution: only a prism along the rotation axis");
    auto r=rho_polygon(p);
    auto branches=branches_angle(p,r.a,r.b,middle,before?1:-1);
    End e{};
    V2 prior{};
    for(auto& branch:branches) {
        size_t k=branch.ie;
        auto f=straight(p[k].p,p[(k+1)%p.size()].p);
        auto a=f(branch.t0),b=f(branch.t1);
        if(distance(a,b)<1e-9) continue;
        if(e.cap.empty()) e.inner=h+angle_round(a,middle);
        else if(distance(a,prior)>1e-8) refuse("partial revolution: end branches do not join");
        e.outer=h+angle_round(b,middle);
        prior=b;
        auto cap=[=](double u,double v) {
            auto q=straight(a,b)(u);
            return axis.rotate({q[0],q[1],z0+(z1-z0)*v},h);
        };
        e.cap.push_back({cap,flat()});
    }
    if(e.cap.empty()) refuse("partial revolution: no end branches");
    return e;
}

void sector_section(Shell& s,AroundAxis axis,Window w,bool lower,bool upper,const Loop& left,const Loop& right,
                  const Loop* disk,const Loop* recess) {
    for(double rad:{w.r0,w.r1}) {
        auto f=[=](double u,double v){
            return axis.point(rad,w.z0+v*(w.z1-w.z0),w.a+u*(w.b-w.a));
        };
        s.piece(f,cylinder(axis.s.p,axis.s.a,rad),rad==w.r0);
    }
    auto rectangle=[&](double h) {
        return poly({axis.point(w.r0,w.z0,h),axis.point(w.r1,w.z0,h),axis.point(w.r1,w.z1,h),axis.point(w.r0,w.z1,h)});
    };
    s.face(around(rectangle(w.b)));
    auto entry=rectangle(w.a);

    if(lower && upper) refuse("partial revolution: two separate entry regions");
    if((lower && disk[0].empty()) || (upper && disk[1].empty()))
        refuse("partial revolution: edge touches the lid at one point");
    Loop hole=left;
    if(!upper && !disk[1].empty()) hole.push_back(disk[1].front());
    append(hole,around(right));
    if(!lower && !disk[0].empty()) hole.push_back(around(disk[0].front()));
    if(!lower && !upper) s.face(entry,{hole});
    else {
        if(upper) std::rotate(hole.begin(),hole.begin()+std::ptrdiff_t(left.size()),hole.end());
        auto& e=entry[upper?2:0];
        hole.insert(hole.begin(),line(e(0),hole.front()(0)));
        hole.push_back(line(hole.back()(1),e(1)));
        auto p=entry.erase(entry.begin()+(upper?2:0));
        entry.insert(p,hole.begin(),hole.end());
        s.face(entry);
    }
    for(int flank=0;flank<=1;++flank) {
        double h=flank?w.z1:w.z0;
        bool open=flank?upper:lower;
        if(!open && !disk[flank].empty()) s.face(flank?around(disk[flank]):disk[flank]);
        auto arc=[=](double rad) -> EdgeCurve {return [=](double u){return axis.point(rad,h,w.a+(w.b-w.a)*u);};};
        auto l=arc(w.r0),r=arc(w.r1);
        Loop lid;
        if(open) {
            auto& in=recess[flank];
            lid.push_back(line(l(0),in.front()(0)));
            append(lid,in);
            lid.push_back(line(in.back()(1),r(0)));
        } else lid.push_back(line(l(0),r(0)));
        append(lid,{r,line(r(1),l(1)),around(l)});
        s.face(flank?lid:around(lid));
    }
}

void partial_revolution(Shell& s,AroundAxis axis,const swept10::dv::Shape& t,double a,double b,double middle,const Window* window) {
    bool cut=window!=nullptr;
    Window w=cut?*window:Window{};
    double z0=cut?std::max(w.z0,t.zlo):t.zlo,z1=cut?std::min(w.z1,t.zhi):t.zhi;
    if(!(z1>z0)) refuse("partial revolution: tool beside the sector");
    std::vector<double> z{z0,z1};
    for(double x:t.kink) if(x>z0 && x<z1) z.push_back(x);
    orders(z);
    Loop left,right;
    Loop disk[2],recess[2];
    for(size_t i=1;i<z.size();++i) {
        double low=z[i-1],high=z[i];
        auto meridian=[&](bool outer) {
            Profile profile=[&](double v){
                double h=low+v*(high-low);
                auto q=t.rho(h,v==0?1:v==1?-1:0);
                return V2{outer?q.b:q.a,h};
            };
            auto g=shape_line(axis,profile);
            if(g.d.type=="spline") refuse("partial revolution: non-elementary meridian");
            return g;
        };
        auto l=meridian(false),r=meridian(true);
        End behind=cut?End{w.a,w.a,{}}:end_position(t,axis,r.f,a,false,middle);
        End before=end_position(t,axis,r.f,b,true,middle);
        auto wall=[&](ShapeLine g,bool outer) {
            double x=outer?behind.outer:behind.inner,y=outer?before.outer:before.inner;
            if(y-x>=2*PI || x>=y) refuse("partial revolution: overlap at a tangent point");
            Field h=[=](double u,double v){return axis.op(g.f(v),x+(y-x)*u);};
            s.piece(h,g.d,cut==outer);
            if(cut) (outer?right:left).push_back([=](double v){return h(0,v);});
            return h;
        };
        auto inner=wall(l,false),outer=wall(r,true);
        for(auto& k:before.cap) s.piece(k.first,k.second,!cut);
        for(auto& k:behind.cap) s.piece(k.first,k.second,cut);
        for(int flank=0;flank<=1;++flank) {
            if(flank?i+1!=z.size():i!=1) continue;
            if(distance(l.f(flank),r.f(flank))<1e-9) continue;
            auto take=[=](Field f) -> EdgeCurve {return [=](double u){return f(u,flank);};};
            auto cap=[&](const End& e) {Loop c;for(auto& x:e.cap) c.push_back(take(x.first));return c;};
            Loop loop=cap(behind);
            if(cut) loop.push_back(line(inner(0,flank),outer(0,flank)));
            loop.push_back(take(outer));
            append(loop,around(cap(before)));
            loop.push_back(around(take(inner)));
            disk[flank]=loop;
            if(cut) recess[flank]=around(Loop(loop.begin()+1,loop.end()));
        }
    }
    if(!cut) {
        if(!disk[0].empty()) s.face(around(disk[0]));
        if(!disk[1].empty()) s.face(disk[1]);
        return;
    }
    sector_section(s,axis,w,z0==w.z0,z1==w.z1,left,right,disk,recess);
}

// Groove all around a cylinder. Parametrize the branches of the envelope along their own contact curve, also near the
// vertical tangent at the root.
void all_around(Shell& s,AroundAxis axis,const Json& j,Window w) {
    double R=w.r1;
    std::string reason;
    auto k=read_curves(j,axis.s,0,R,reason);
    if(!reason.empty()) refuse("rotation: "+reason);
    auto parts=pieces(k);
    double a=R;
    for(auto& x:parts) a=std::min({a,x.r0,x.r1});
    if(!(a>0 && a<R)) refuse("rotation: no groove between axis and cylinder");
    Shadow sch{k,parts,0,0};
    std::vector<Profile> groove;
    auto point=[&](V2 p,V2 q){if(distance(p,q)>1e-9) groove.push_back(straight(p,q));};
    V2 start{0,w.z0},end{0,w.z1};
    point(start,{R,w.z0});
    for(int sign:{-1,1}) {
        auto E=sch.envelope(a,R,sign);
        if(sign<0) std::reverse(E.begin(),E.end());
        for(auto& e:E) {
            auto d=parts[e.s];
            double t0=sch.sigma(d,e.q0),t1=sch.sigma(d,e.q1);
            if(sign<0) std::swap(t0,t1);
            auto curve=k[d.k].f;
            Profile f=[=](double u) {
                V3 p,dp;
                curve(t0+(t1-t0)*u,p,dp);
                return V2{dmath::hypot(p[0],p[1]),p[2]};
            };
            for(int i=0;i<=64;++i) {
                double z=f(i/64.)[1];
                if(z<=w.z0 || z>=w.z1) refuse("rotation: groove runs through an end face");
            }
            point(groove.back()(1),f(0));
            groove.push_back(f);
        }
    }
    point(groove.back()(1),{R,w.z1});
    point({R,w.z1},end);
    point(end,start);
    revolve(s,axis,0,2*PI,groove);
}


// If the rotation axis lies in the disk, the inner wall disappears. The two end arcs continue to their intersection in
// the bisector plane.
double end_arc(double D,double r,double angle) {
    return PI-angle/2+dmath::asin(std::min(1.,D/r*dmath::sin(angle/2)));
}
void sliding_disk(Shell& s,AroundAxis axis,double D,double r,double z0,double z1,
                       double a,double b,const Json* work) {
    if(!(D>0 && D<r && b-a<=PI)) refuse("rotation: innermost contact of the disk not unique");
    Loop disk[2];
    auto wall=[&](V3 c,double R,double x,double y){
        auto f=[=](double u,double v) {
            double h=x+(y-x)*u;
            return c+axis.point(R,z0+(z1-z0)*v,h)-axis.s.p;
        };
        s.piece(f,cylinder(c,axis.s.a,R),work!=nullptr);
        for(int i:{0,1}) disk[i].push_back([=](double u){return f(u,i);});
    };
    bool cut=work!=nullptr;
    Box d;
    if(cut) {
        d=read_box(*work);
        V3 p=axis.s.p-d.o;
        if(norm(d.e[2]-axis.s.a)>1e-10) refuse("rotation: plate not perpendicular to the rotation axis");
        double low=d.lo[2]-dot(p,axis.s.a),high=d.hi[2]-dot(p,axis.s.a);
        if(z0<=low || z0>=high || z1<=high) refuse("rotation: shallow plunge through one end face required");
        for(int i:{0,1}) if(dot(p,d.e[i])-D-r<=d.lo[i] || dot(p,d.e[i])+D+r>=d.hi[i])
            refuse("rotation: plunge can touch the plate edge");
        z1=high;
    }
    double v=end_arc(D,r,b-a);
    wall(axis.point(D,0,a),r,a-v,a);
    wall(axis.s.p,D+r,a,b);
    wall(axis.point(D,0,b),r,b,b+v);
    s.face(cut?disk[0]:around(disk[0]));
    if(cut) box_wall(s,d,5,around(disk[1]));
    else s.face(disk[1]);
}

void sphere_arc(Shell& s,AroundAxis axis,V3 m,double r,double a,double b) {
    double D=dmath::hypot(m[0],m[1]),phi=dmath::atan2(m[1],m[0]);
    if(!(b-a<=PI && D>0 && r>0 && instr::abs(r-D)>1e-10))
        refuse("rotation: horn point or overlapping end arcs of a ball");
    a+=phi;
    b+=phi;
    double v0=dmath::acos(std::min(1.,D/r));
    std::vector<double> knots{-PI/2,-v0,v0,PI/2};
    orders(knots);
    for(size_t i=1;i<knots.size();++i) {
        double va=knots[i-1],vb=knots[i];
        bool inner=D>=r*dmath::cos((va+vb)/2);
        // z follows the latitude. Where the polar radius becomes zero the inner lateral face stops and the bisector
        // plane bounds the end positions.
        for(int flank:{-1,1}) {
            if(flank<0 && !inner) continue;
            auto f=[=](double u,double v) {
                const auto h=dmath::sincos(va+(vb-va)*v);
                return axis.point(D+flank*r*h.c,m[2]+r*h.s,a+(b-a)*u);
            };
            s.piece(f,torus(axis.point(0,m[2],0),axis.s.a,D,r),flank<0);
        }
        for(int flank:{-1,1}) {
            double phi0=flank<0?a:b;
            V3 c=axis.point(D,m[2],phi0);
            auto f=[=](double u,double v){
                double h=va+(vb-va)*v,rr=r*dmath::cos(h);
                double t=inner?PI:end_arc(D,rr,b-a);
                return c+axis.point(rr,r*dmath::sin(h),phi0+flank*t*u)-axis.s.p;
            };
            s.piece(f,sphere(c,r),flank<0);
        }
    }
}

// Obliquely placed cylinder. In the basis (U,V) of the end face the two solutions of n·v=0 on a lateral circle are
// diametrical. If the cylinder lies entirely beside the plane through both axis directions, the end faces each keep
// one sign of n·v, also along their edges.
void skew(Shell& s,AroundAxis axis,V3 p,V3 q,double r,double a,double b,Window w) {
    if(q[2]<p[2]) std::swap(p,q);
    auto A=unit(q-p);
    double st=dmath::hypot(A[0],A[1]),ct=A[2];
    if(!(ct>1e-10 && st>1e-10 && b-a<=PI))
        refuse("rotation: cylinder requires an oblique axis and at most half a turn");
    V3 X{A[0]/st,A[1]/st,0},V{-X[1],X[0],0},U=cross(V,A);
    double y=dot(p,V);
    if(!(instr::abs(y)>r)) refuse("rotation: contact line across the flat end of the oblique cylinder");
    // At every height the ellipse of the extended lateral surface has exactly one nearest and one farthest point if
    // its center lies further from O than the largest distance to its evolute.
    double d=st*r/ct;
    double lo=dot(p,X)-d*st,hi=dot(q,X)+d*st;
    double M=dmath::hypot(std::max({lo,-hi,0.}),y);
    if(M<=r*st*st/(ct*ct)) refuse("rotation: contact folds over on the oblique cylinder");
    if(dmath::hypot(std::max({dot(p,X),-dot(q,X),0.}),y)-r<=w.r0 ||
       dmath::hypot(std::max(instr::abs(dot(p,X)),instr::abs(dot(q,X))),y)+r>=w.r1 ||
       p[2]-st*r<=w.z0 || q[2]+st*r>=w.z1)
        refuse("rotation: oblique cylinder touches the workpiece edge");
    revolve(s,axis,0,2*PI,{
        straight({w.r0,w.z0},{w.r1,w.z0}),straight({w.r1,w.z0},{w.r1,w.z1}),
        straight({w.r1,w.z1},{w.r0,w.z1}),straight({w.r0,w.z1},{w.r0,w.z0})});
    s.part=-1;
    auto angle=[=](double v){return dmath::atan2(ct*y,dot(p+v*(q-p),X));};
    auto lateral=[=](double u,double v,double h){
        double t=angle(v)+u*PI;
        return axis.rotate(p+v*(q-p)+r*on_circle(t,U,V),h);
    };
    for(int k:{0,1}) {
        double h=k?a:b;
        V3 c=axis.rotate(p,h);
        s.piece([=](double u,double v){return lateral(k+u,v,h);},cylinder(c,axis.rotate(q,h)-c,r),true);
        // The lateral arc at u=k runs upward for the positive half.
        auto field=[=](double u,double v){return lateral(k,v,a+(b-a)*u);};
        s.piece(field,{},k==0);
    }
    for(int k:{0,1}) {
        bool before=(k==0)==(y>0);
        double h=before?b:a;
        Loop l;
        for(int i:{0,1}) l.push_back([=](double u){return lateral(i+u,k,h);});
        s.face(k?around(l):l);
        // Only the half where end face and lateral face have different signs leaves a trace of the sharp edge on the
        // envelope.
        auto field=[=](double u,double v){return lateral((before?1:0)+v,k,a+(b-a)*u);};
        s.piece(field,{},(k==0)==before);
    }
}



// A transverse cylinder cuts every horizontal plane in a rectangle. If the axes intersect, the outer vertices on both
// ends are equally far from the intersection point of the axes. Their tracks each bound a spherical zone. The end
// positions meet along the bisector planes.
void transverse(Shell& s,AroundAxis axis,double l,double h,double r,double z0,double a,double b) {
    double d=dmath::tan((b-a)/2);
    if(!(b-a<PI && std::min(l,h)>r*std::max(d,1/d)))
        refuse("rotation: end positions do not join the spherical zone of the transverse cylinder");
    for(int k:{0,1}) {
        double L=k?l:h,phi=a+k*PI;
        auto part=[=](double v){return V2{r*dmath::sin((v-.5)*PI),r*dmath::cos((v-.5)*PI)};};
        auto zone=[=](double u,double v) {
            auto p=part(v);
            double angle=dmath::atan2(p[1],L);
            return axis.point(dmath::hypot(p[1],L),z0+p[0],phi-angle+u*(b-a+2*angle));
        };
        s.piece(zone,sphere(axis.point(0,z0,0),dmath::hypot(L,r)));
        for(int flank:{-1,1}) {
            double q=flank>0?phi+b-a:phi;
            auto side_ix=[=](double u,double v){
                auto p=part(v);
                return axis.rotate({(1-u)*d*p[1]+u*L,flank*p[1],z0+p[0]},q);
            };
            V3 c=axis.point(0,z0,0);
            s.piece(side_ix,cylinder(c,axis.point(1,z0,q)-c,r),flank>0);
            s.piece([=](double u,double v){return axis.point(u*L,z0+flank*r,phi+v*(b-a));},flat(),flank<0);
        }
    }
}

// If the rectangle of the horizontal section lies in an open quadrant (touching the axes allowed), the two opposite
// corners bound the shadow. The two pairs of corners each carry one side of every end position.
void beside(Shell& s,AroundAxis axis,double D,double l,double h,double r,double z0,double a,double b) {
    if(!(D>=r && l>=-1e-12 && h>l && b-a<=PI))
        refuse("rotation: horizontal cylinder section spans several quadrants");
    std::vector<double> knots{-PI/2,PI/2};
    if(D==r && l==0) knots.insert(knots.begin()+1,0.);
    for(size_t i=1;i<knots.size();++i) {
        double va=knots[i-1],vb=knots[i];
        auto point=[=](double x,double y,double v,double phi){
            const auto t=dmath::sincos(va+(vb-va)*v);
            return axis.rotate({D+x*r*t.c,y,z0+r*t.s},phi);
        };
        for(int flank:{-1,1}) {
            double phi=flank>0?b:a,y=flank>0?h:l;
            auto end=[=](double u,double v){return point(2*u-1,y,v,phi);};
            auto side_ix=[=](double u,double v){return point(-flank,l+u*(h-l),v,phi);};
            auto wall=[=](double u,double v){return point(flank,y,v,a+u*(b-a));};
            s.piece(end,flat(),flank>0);
            s.piece(side_ix,cylinder(axis.point(D,z0,phi),axis.rotate({0,1,0},phi)-axis.s.p,r),flank>0);
            Surface d;
            if(y==0) d=torus(axis.point(0,z0,0),axis.s.a,D,r);
            s.piece(wall,d,flank<0);
        }
    }
    for(int flank:{-1,1})
        s.piece([=](double u,double v){
            return axis.rotate({D,l+u*(h-l),z0+flank*r},a+v*(b-a));
        },flat(),flank<0);
}

// A cone that intersects the rotation axis in an interior point O of its own axis. Along a ray through O the distance
// to the boundary depends only on t = direction · cone axis. On the lateral surface it is l*k/(sqrt(1-t²)-k*t), at the
// base the minimum with L/t. The maximum over the motion therefore lies at one of the two extreme t or on the rim
// circle t=L/hypot(L,r).
void cross_cone(Shell& s,AroundAxis axis,V3 p,V3 q,double r,double a,double b) {
    V3 W=unit(q-p);
    double c=dmath::hypot(W[0],W[1]),z=W[2],H=(b-a)/2;
    if(!(c>0 && z>0 && H<PI/2 && r>0))
        refuse("rotation: cone requires an inclined axis and an arc smaller than pi");
    double l=-dot(p,V3{W[0],W[1],0})/(c*c),L=norm(q-p)-l;
    V3 m=p+l*W;
    if(dmath::hypot(m[0],m[1])>1e-10 || !(l>0 && L>0))
        refuse("rotation: axes do not intersect inside the cone");
    double k=r/(l+L),delta=dmath::atan(k),beta=dmath::atan2(z,c),U=L/dmath::hypot(L,r);
    if(!(delta<beta && beta+delta<PI/2 && U>dmath::hypot(z,c*dmath::cos(H))))
        refuse("rotation: visible end face or coinciding tangent of the cone");
    double middle=(a+b)/2+dmath::atan2(W[1],W[0]);
    double bound=H+dmath::acos(instr::sqrt(U*U-z*z)/c);
    if(bound<=PI-H) refuse("rotation: end branch cuts the inner wall for a short arc");
    V3 O=axis.point(0,m[2],0);
    // In a meridian at angle phi from the middle the nearest and farthest position give t = z sin(latitude)+g
    // cos(latitude). Where both lateral surfaces reach equally far, asin(t_min)+asin(t_max)=-2 delta.
    auto large=[=](double f){return c*dmath::cos(std::max(0.,f-H));};
    auto small=[=](double f){return c*dmath::cos(std::min(PI,f+H));};
    auto seam=[=](double f){
        // For the mean x and the half difference y of both t, x²+k²y²=sin²(delta) with x<0. This is quadratic in tan.
        double d=dmath::sin(delta),mid_value=(small(f)+large(f))/2,difference=(large(f)-small(f))/2;
        double A=z*z-d*d,B=z*mid_value,C=mid_value*mid_value+k*k*difference*difference-d*d;
        if(B*B-A*C<0) refuse("rotation: intersection branch of the cone vanishes");
        return dmath::atan((-B-instr::sqrt(B*B-A*C))/A);
    };
    double frac=(PI/2-beta)/(PI/2+seam(PI-H));
    if(!(frac>0 && frac<1)) refuse("rotation: cone apex falls inside the seam");
    auto slice=[=](double f) {
        double g=large(f),y=seam(f);
        double top=f>=PI-H?-beta:frac*(y+PI/2)-PI/2;
        double width=dmath::atan2(z,f>bound?large(bound):g);
        double half=f>=bound?0:dmath::acos(std::min(1.,U/dmath::hypot(z,g)));
        if(!(top<y && y<width-half && width+half<PI/2))
            refuse("rotation: intersection branches of the cone swap");
        return std::array<double,6>{-PI/2,top,y,width-half,width+half,PI/2};
    };
    std::array<double,5> cells{0,H,PI-H,bound,PI};
    for(size_t i=1;i<cells.size();++i) for(int flank:{-1,1}) for(int face=0;face<5;++face) {
        double fa=cells[i-1],fb=cells[i],fm=(fa+fb)/2;
        bool zone=face==3,low=face<2;
        if(zone && fa>=bound) continue;
        auto radius=[=](double f,double v){
            auto row=slice(f);
            double t=row[face]+v*(row[face+1]-row[face]);
            double x=dmath::cos(t),y=dmath::sin(t),g=low?small(f):large(f);
            double h=dmath::hypot(instr::sqrt((c-g)*(c+g)),z*x-g*y);
            double d=zone?dmath::hypot(L,r):l*k/(h-k*(z*y+g*x));
            return V2{d*x,m[2]+d*y};
        };
        Surface surface;
        if(zone) surface=sphere(O,dmath::hypot(L,r));
        else if(low?fm>PI-H:fm<H) {
            // The stationary position follows the meridian. The generatrix of the original cone itself becomes a cone.
            surface=shape_line(axis,[=](double v){return radius(fm,v);}).d;
        } else {
            // The extrema are fixed end positions. The surface is the cone itself, bounded by the seam and the end
            // circle.
            V3 n=axis.point(c,z,middle+flank*(low?-H:H))-axis.s.p;
            surface=cone(O,n,k*l,delta);
        }
        auto f=[=](double u,double v){
            double phi=fa+(fb-fa)*(fb==bound?u*(2-u):u);
            return axis.op(radius(phi,v),middle+flank*phi);
        };
        s.piece(f,surface,flank<0);
    }
}


// Two overlapping solids of revolution on one axis. A section with a horizontal plane gives a disk and an ellipse. Per
// radius take the union of the swept angle intervals. With enough rotation they always overlap and the foremost of the
// two end positions suffices. The jump of the foremost angle at a radial tangent point also gives a piece of envelope.
template<class F> double transition(double a,double b,F f) {
    if(!(f(a)<0 && f(b)>0)) refuse("rotation: transition between contact curves not enclosed");
    for(int i=0;i<64;++i) {
        double x=(a+b)/2;
        if(f(x)<0) a=x; else b=x;
    }
    return (a+b)/2;
}

struct Overlap {
    double D,R,r,c,tan_angle,middle,start;
    double contact[2]{},swap_ends[2]{};

    double radius(double h) const {return instr::sqrt(std::max(0.,(R-h)*(R+h)));}
    V2 ellipse(double h,double t) const {
        const auto w=dmath::sincos(t);
        return {D+r*w.c,tan_angle*h+(r/c)*w.s};
    }
    // Zeros of (x²+y²)' on the ellipse. Below the curvature bound checked beforehand there is one on each of the two
    // chosen quadrants.
    double touch(double h,int flank) const {
        double p=flank?PI:0,k=tan_angle,angle=dmath::atan(k*h/(c*D));
        for(int i=0;i<12;++i) {
            double u=dmath::sin(angle),v=dmath::cos(angle);
            double a=k*h/c+r*k*k*dmath::sin(p+angle),b=r*k*k*dmath::cos(p+angle);
            double step=(D*u-a*v)/((D-b)*v+a*u);
            angle-=step;
            if(instr::abs(step)<1e-14) return p+angle;
        }
        refuse("rotation: radial tangent of the ellipse not determined");
    }
    double radial(double h,int flank) const {
        auto p=ellipse(h,touch(h,flank));
        return dmath::hypot(p[0],p[1]);
    }
    double ending(double h,int flank) const {
        if(h<=start) return PI/2;
        if(h>=contact[flank]) return touch(h,flank);
        // Section of the circle where the two surfaces intersect.
        double x=dmath::asin(std::clamp((middle-h)/(r*tan_angle*c),-1.,1.));
        return flank?PI-x:x;
    }
    double arc(double h,int flank) const {
        if(h<=start) return PI/2;
        if(h>=swap_ends[flank]) return 0;
        double d=flank?-1.:1.;
        if(h<=contact[flank]) {
            auto p=ellipse(h,ending(h,flank));
            return dmath::atan2(p[1],d*(p[0]-D));
        }
        double x=radial(h,flank),y=radius(h);
        return dmath::acos(std::clamp(d*((x-D)*(x+D)-y*y)/(2*D*y),-1.,1.));
    }
};

void unite(Shell& s,AroundAxis axis,Window w,const Json& j,double a,double b) {
    if(j.size()!=3) refuse("rotation: union requires two overlapping tools");
    const Json* x=&j[1],*y=&j[2];
    if(is_kind(*x,"cylinder")) std::swap(x,y);
    if(!is_kind(*x,"sphere") || !is_kind(*y,"cylinder"))
        refuse("rotation: overlapping end positions only for disk and ellipse sections");
    auto p=axis.s.to((*x)[1].v3()),u=axis.s.to((*y)[1].v3()),v=axis.s.to((*y)[2].v3());
    if(v[2]<u[2]) std::swap(u,v);
    auto n=unit(v-u);
    double R=(*x)[2].num(),r=(*y)[3].num(),D=dmath::hypot(p[0],p[1]),z=p[2];
    double c=n[2],d=dmath::hypot(n[0],n[1]),H=w.z1-z;
    if(!(D>R && R>r && r>0 && c>1e-9 && d>1e-9 && z-R>w.z0 && H>R))
        refuse("rotation: union requires an internal ball and an inclined cylinder");
    if(norm(cross(u-p,n))>1e-10 || norm(u-p)>=instr::sqrt(R*R-r*r) || v[2]-r*d<=w.z1)
        refuse("rotation: only coaxial overlap without visible end faces");
    if(instr::abs(n[0]*p[0]+n[1]*p[1])>1e-10 || p[0]*n[1]-p[1]*n[0]<=0)
        refuse("rotation: ellipse does not move forward tangentially");
    double k=d/c,M=std::max(R,k*H+r/c);
    if(D-M<=w.r0 || D+M>=w.r1) refuse("rotation: union can touch the side wall");
    double margin=dmath::asin(M/D),phi=dmath::atan2(p[1],p[0]);
    a+=phi;
    b+=phi;
    if(!(a+margin<w.a && a-margin>w.b-2*PI && b-margin>w.a && b+margin<w.b))
        refuse("rotation: insufficient overlap of the angle intervals");
    double m=c*instr::sqrt(R*R-r*r);
    Overlap g{D,R,r,c,k,m,m-r*d};
    if(!(g.start>r*d && D>2*r*k*k && g.start>k*g.radius(g.start) && dmath::hypot(D-r,k*H)<D))
        refuse("rotation: non-monotone transition from disk to ellipse");
    std::vector<double> knots{-R,g.start,H};
    for(int i:{0,1}) {
        // First the intersection circle passes over the tangent point, then the ellipse takes over the radial boundary
        // of the common shadow.
        g.contact[i]=transition(g.start,R,[&](double h){return h-m+r*d*dmath::sin(g.touch(h,i));});
        g.swap_ends[i]=transition(g.contact[i],R,[&](double h){
            return (i?-1:1)*(g.radial(h,i)-D)-g.radius(h);
        });
        knots.push_back(g.contact[i]);
        knots.push_back(g.swap_ends[i]);
    }
    orders(knots);
    Loop entry[2],lid[2],disk[2];
    V3 C=axis.point(D,z,b);
    auto circle=sphere(C,R),lateral=cylinder(C,axis.rotate({0,d,c},b)-axis.s.p,r);
    auto band=torus(axis.point(0,z,0),axis.s.a,D,R);
    for(size_t j0=1;j0<knots.size();++j0) {
        double low=knots[j0-1],high=knots[j0],mid=(low+high)/2;
        auto height=[=](double t) {
            if(t==0) return low;
            if(t==1) return high;
            if(low==-R) return R*dmath::sin((PI/2+dmath::asin(high/R))*t-PI/2);
            if(low==g.start) t=t*t;
            if(high==g.swap_ends[0] || high==g.swap_ends[1]) t=t*(2-t);
            return low+(high-low)*t;
        };
        for(int i:{1,0}) {
            double sign=i?-1.:1.;
            bool first=mid<g.swap_ends[i];
            auto wall=[=](double f,double t) {
                double h=height(t);
                if(first) return axis.point(D+sign*g.radius(h),z+h,w.a+f*(b-w.a));
                return axis.point(g.radial(h,i),z+h,w.a+f*(b-w.a));
            };
            s.piece(wall,first?band:Surface{},!i);
            entry[i].push_back([=](double t){return wall(0,t);});
            if(high==H) lid[1].push_back([=](double f){return wall(i?f:1-f,1);});
            auto end=[=](double f,double t) {
                double h=height(t),q=g.radius(h);
                const auto v0=dmath::sincos(f*g.arc(h,i));
                return axis.rotate({D+sign*q*v0.c,q*v0.s,z+h},b);
            };
            if(first) s.piece(end,circle,!i);
            if(mid>g.contact[i]) {
                auto jump=[=](double f,double t) {
                    double h=height(t);
                    auto e=g.ellipse(h,g.touch(h,i));
                    auto q=end(1,t)-axis.s.p;
                    double begin=first?dmath::atan2(dot(q,axis.s.v),dot(q,axis.s.u)):b;
                    double end_angle=b+dmath::atan2(e[1],e[0]);
                    double length=std::remainder(end_angle-begin,2*PI);
                    return axis.point(dmath::hypot(e[0],e[1]),z+h,end_angle-(1-f)*length);
                };
                s.piece(jump,{},!i);
                if(high==H) lid[1].insert(lid[1].end()-(i?0:1),[=](double f){return jump(i?f:1-f,1);});
            }
        }
        if(mid>g.start) {
            auto end=[=](double f,double t) {
                double h=height(t);
                auto q=g.ellipse(h,(1-f)*g.ending(h,1)+f*g.ending(h,0));
                return axis.rotate({q[0],q[1],z+h},b);
            };
            s.piece(end,lateral);
            if(high==H) lid[1].insert(lid[1].begin()+2,[=](double f){return end(f,1);});
        }
    }
    disk[1]=around(lid[1]);
    disk[1].insert(disk[1].begin(),line(lid[1].front()(0),lid[1].back()(1)));
    sector_section(s,axis,w,false,true,entry[1],entry[0],disk,lid);
}

} // namespace

void rotate(Shell& s,const Recipe& r) {
    auto bw=r.motion;
    auto& j=*r.tool;
    AroundAxis axis{system(bw.p,bw.axis)};
    double a=std::min(bw.from,bw.until),b=std::max(bw.from,bw.until);
    bool whole=b-a>=2*PI-1e-12;
    if(!(a<b)) refuse("rotation: empty angle interval");
    if(is_kind(j,"cone") && !r.workpiece && j[3].num()==0)
        return cross_cone(s,axis,axis.s.to(j[1].v3()),axis.s.to(j[2].v3()),j[4].num(),a,b);
    if(is_kind(j,"sphere")) {
        if(r.workpiece) refuse("rotation: ball arc through a workpiece");
        return sphere_arc(s,axis,axis.s.to(j[1].v3()),j[2].num(),a,b);
    }
    if(is_kind(j,"cylinder") && !whole) {
        V3 p=axis.s.to(j[1].v3()),q=axis.s.to(j[2].v3());
        double R=j[3].num();
        if(dmath::hypot(q[0]-p[0],q[1]-p[1])<1e-10 && dmath::hypot(p[0],p[1])<R) {
            double phi=dmath::atan2(p[1],p[0]);
            return sliding_disk(s,axis,dmath::hypot(p[0],p[1]),R,std::min(p[2],q[2]),std::max(p[2],q[2]),a+phi,b+phi,r.workpiece);
        }
        if(!r.workpiece && instr::abs(q[2]-p[2])<1e-10) {
            V3 Y=unit(q-p),X=cross(Y,V3{0,0,1});
            double l=dot(p,Y),h=dot(q,Y),D=dot(p,X),phi=dmath::atan2(X[1],X[0]);
            if(instr::abs(D)<1e-10)
                return transverse(s,axis,-l,h,R,p[2],a+phi+PI/2,b+phi+PI/2);
            return beside(s,axis,D,l,h,R,p[2],a+phi,b+phi);
        }
    }
    if(!r.workpiece || is_kind(*r.workpiece,"cuboid")) {
        ShapePtr t=read_shape(j,axis.s);
        if(!whole) {
            if(r.workpiece) refuse("rotation: plunge into a workpiece that is not rotationally symmetric");
            double x,y;
            window(*t,x,y);
            if(y-x>b-a || y-x+b-a>=2*PI) refuse("rotation: angle windows overlap");
            return partial_revolution(s,axis,*t,a,b,(x+y)/2,nullptr);
        }
        if(r.workpiece) {
            Box d=read_box(*r.workpiece);
            double R=0;
            for(auto& x:t->covering()) R=std::max(R,dmath::hypot(x.first[0],x.first[1])+x.second);
            for(int i=0;i<3;++i) for(double z:{t->zlo,t->zhi}) {
                double m=dot(axis.point(0,z,0)-d.o,d.e[i]),dr=R*norm(cross(axis.s.a,d.e[i]));
                if(m-dr<=d.lo[i] || m+dr>=d.hi[i]) refuse("rotation: cavity can touch the box");
            }
            box_wall(s,d);
            s.part=-1;
        }
        return revolve(s,axis,0,2*PI,bounds(t,{0,0,t->zlo,t->zhi,0,2*PI},false),s.part<0);
    }
    auto& wj=*r.workpiece;
    Window w{};
    if(is_kind(wj,"ring_sector")) {
        w={wj[1][0].num(),wj[1][1].num(),wj[2][0].num(),wj[2][1].num(),wj[3][0].num()*PI/180,wj[3][1].num()*PI/180};
        if(!(w.r0>0 && w.r1>w.r0 && w.z1>w.z0 && w.b>w.a && w.b-w.a<=PI))
            refuse("rotation: unknown sector range");
        if(is_kind(j,"union")) return unite(s,axis,w,j,a,b);
    } else if(is_kind(wj,"cylinder") || is_kind(wj,"tube")) {
        V3 p=axis.s.to(wj[1].v3()),q=axis.s.to(wj[2].v3());
        if(dmath::hypot(p[0],p[1])>1e-10 || dmath::hypot(q[0],q[1])>1e-10)
            refuse("rotation: workpiece not concentric with the axis");
        w={wj.size()>4?wj[3].num():0,wj[wj.size()-1].num(),std::min(p[2],q[2]),std::max(p[2],q[2]),0,2*PI};
        if(!whole && is_kind(j,"cylinder") && w.r0>0)
            return skew(s,axis,axis.s.to(j[1].v3()),axis.s.to(j[2].v3()),j[3].num(),a,b,w);
        if(!whole) refuse("rotation: incomplete revolution through a round workpiece");
        if(w.r0==0 && is_kind(j,"revolved_profile") && norm(cross(axis.s.a,j[2].v3()))>1e-10)
            return all_around(s,axis,j,w);
    } else refuse("rotation: workpiece must be a box, ring sector or cylinder");
    ShapePtr t=read_shape(j,axis.s);
    if(!whole) {
        double x,y;
        window(*t,x,y);
        if(a+y>=w.a || a+x<=w.b-2*PI || b+y>=w.a+2*PI) refuse("rotation: sector touched at the start already or traversed twice");
        if(b+x<=w.b) {
            if(b+x<=w.a || b+y>=w.b || b-a<y-x) refuse("rotation: end position cuts the entry or exit");
            for(auto& p:t->covering()) {
                double D=dmath::hypot(p.first[0],p.first[1]);
                if(D-p.second<=w.r0 || D+p.second>=w.r1) refuse("rotation: end position touches the inner or outer wall");
            }
            return partial_revolution(s,axis,*t,a,b,(x+y)/2,&w);
        }
    }
    revolve(s,axis,w.a,w.b,bounds(t,w,true));
}
} // namespace wkern::body_sweep
