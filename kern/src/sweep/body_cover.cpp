// See body_cover.h.
#include "sweep/body_cover.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
using Corners=std::array<std::array<double,2>,3>;
struct Flat { std::vector<std::array<P,3>> list; std::vector<std::pair<int,Corners>> origin; double deviation=0; std::vector<double> each; };
// The patches as triangles with their corners on them, at most `flat` away from them. origin: patch, and a and b of the corners;
// deviation: twice the largest distance measured; each: the same per patch.
Flat triangles(const std::vector<ContactPatch>& patches,double flat) {
    std::vector<Flat> per(patches.size());
    threads::for_all(patches.size(),[&](std::size_t i) {
        const ContactPatch& q=patches[i];
        // The chord error falls with the square of the number of parts; measured with 2 x 2 parts first.
        int na=2,nb=2;
        for (int round=0;;++round) {
            double a=0,b=0,c=0;
            for (int j=0;j<na;++j) for (int k=0;k<nb;++k) {
                const double x0=double(j)/na,x1=double(j+1)/na,y0=double(k)/nb,y1=double(k+1)/nb,x=.5*(x0+x1),y=.5*(y0+y1);
                const P p=q(x0,y0),r=q(x1,y0),s=q(x1,y1),t=q(x0,y1);
                a=std::max({a,norm(q(x,y0)-(p+r)*.5),norm(q(x,y1)-(t+s)*.5)});
                b=std::max({b,norm(q(x0,y)-(p+t)*.5),norm(q(x1,y)-(r+s)*.5)});
                c=std::max(c,norm(q(x,y)-(p+s)*.5));
            }
            per[i].deviation=2*std::max({a,b,c});
            if (per[i].deviation<=flat || round==8) break;
            const double most=std::max({a,b,c});
            const int wa=a>.25*most || c>=most?int(std::ceil(na*instr::sqrt(std::max(a,.5*c)*2.2/flat))):na;
            const int wb=b>.25*most || c>=most?int(std::ceil(nb*instr::sqrt(std::max(b,.5*c)*2.2/flat))):nb;
            na=std::min(256,std::max(na+(a>=b?1:0),wa)); nb=std::min(256,std::max(nb+(b>a?1:0),wb));
        }
        std::vector<P> v;
        for (int j=0;j<=na;++j) for (int k=0;k<=nb;++k) v.push_back(q(double(j)/na,double(k)/nb));
        auto append=[&](const std::array<std::array<int,2>,3>& node) {
            std::array<P,3> t;
            Corners at;
            for (std::size_t m=0;m<3;++m) { const auto [j,k]=node[m]; t[m]=v[std::size_t(j*(nb+1)+k)]; at[m]={double(j)/na,double(k)/nb}; }
            per[i].list.push_back(t);
            per[i].origin.push_back({int(i),at});
        };
        for (int j=0;j<na;++j) for (int k=0;k<nb;++k) {
            append({{{j,k},{j+1,k},{j+1,k+1}}});
            append({{{j,k},{j+1,k+1},{j,k+1}}});
        }
    });
    Flat r;
    for (auto& q:per) {
        r.list.insert(r.list.end(),q.list.begin(),q.list.end());
        r.origin.insert(r.origin.end(),q.origin.begin(),q.origin.end());
        r.deviation=std::max(r.deviation,q.deviation);
        r.each.push_back(q.deviation);
    }
    return r;
}
// Second derivatives of half the squared distance to a point over the parameters of a patch.
struct Bend { double aa,ab,bb; };
// The step (da, db) from (a, b) down to the lowest place of a quadratic over the unit square; g: minus its gradient.
std::array<double,2> down(const Bend& h,double ga,double gb,double a,double b) {
    auto keep=[](double x,double at) { return std::min(std::max(x,-at),1-at); };   // at + the step stays within [0, 1]
    const double k=h.aa*h.bb-h.ab*h.ab;
    const double da=(ga*h.bb-gb*h.ab)/k,db=(gb*h.aa-ga*h.ab)/k;
    if (keep(da,a)==da && keep(db,b)==db) return {da,db};
    // It lies on a side: the best of the sides that the free step crosses.
    std::array<double,2> best{0,0};
    double least=1e300;
    auto offer=[&](double x,double y) {
        const double f=.5*(h.aa*x*x+2*h.ab*x*y+h.bb*y*y)-ga*x-gb*y;
        if (f<least) { least=f; best={x,y}; }
    };
    if (const double x=keep(da,a);x!=da) offer(x,keep((gb-h.ab*x)/h.bb,b));
    if (const double y=keep(db,b);y!=db) offer(keep((ga-h.ab*y)/h.aa,a),y);
    return best;
}
// Nearest point of a patch on the unit square, from a place nearby. Gauss-Newton alone overshoots where the point is farther away than the
// patch is curved; the missing second-order part follows from the steps (the secant update of Dennis, Gay and Welsch 1981, of rank
// one), and a step that leads farther away is halved.
double foot(const ContactPatch& q,P p,double& a,double& b,P& x,P& n) {
    P xa,xb;
    q.at(a,b,x,&xa,&xb);
    Bend s{0,0,0};
    const auto at=[](double t) { return t<1e-14?0:t>1-1e-14?1:t; };         // on a side is on it exactly
    for (int i=0;i<60;++i) {
        const P e=p-x;
        const double ga=dot(e,xa),gb=dot(e,xb);
        const Bend j{dot(xa,xa),dot(xa,xb),dot(xb,xb)},full{j.aa+s.aa,j.ab+s.ab,j.bb+s.bb};
        auto regular=[&](const Bend& h) { return h.aa>.05*j.aa && h.bb>.05*j.bb && h.aa*h.bb-h.ab*h.ab>.05*(j.aa*j.bb-j.ab*j.ab) && h.aa*h.bb-h.ab*h.ab>1e-12*j.aa*j.bb; };
        double da=0,db=0;
        if (regular(full) || regular(j)) {
            const auto d=down(regular(full)?full:j,ga,gb,a,b);
            da=d[0]; db=d[1];
        }
        else if (j.aa>=j.bb && j.aa>0) da=std::min(std::max(ga/j.aa,-a),1-a);
        else if (j.bb>0) db=std::min(std::max(gb/j.bb,-b),1-b);
        const P ahead=xa*da+xb*db;
        const double step=norm(ahead),before=norm(e);
        if (step<1e-9) { a=at(a+da); b=at(b+db); x=x+ahead; break; }       // on the surface up to the square of that
        P y,ya,yb;
        for (int k=0;;++k) {
            q.at(a+da,b+db,y,&ya,&yb);
            // Farther only by the rounding of the two lengths is not farther.
            if (norm(p-y)<=before+1e-15*(norm(p)+before) || k==30 || step<1e-11) break;
            da*=.5; db*=.5;
        }
        const P r=y-p;
        const double va=dot(ya-xa,r)-s.aa*da-s.ab*db,vb=dot(yb-xb,r)-s.ab*da-s.bb*db,w=va*da+vb*db;
        if (instr::abs(w)>1e-8*dmath::hypot(va,vb)*dmath::hypot(da,db)) { s.aa+=va*va/w; s.ab+=va*vb/w; s.bb+=vb*vb/w; }
        a=at(a+da); b=at(b+db); x=y; xa=ya; xb=yb;
        if (step<1e-11) break;
    }
    n=cross(xa,xb);
    return norm(p-x);
}
// The angle that a patch takes up around its point (a, b), over the length of the normal n there.
double corner_weight(const ContactPatch& q,double a,double b,P& n) {
    constexpr double pi=3.14159265358979323846;
    const bool sa=a==0 || a==1,sb=b==0 || b==1;
    P x,xa,xb;
    double angle=sa || sb?pi:2*pi;
    if ((sa && sb) || !(norm(n)>0)) {
        q.at(a,b,x,&xa,&xb);
        const double m=norm(xa)*norm(xb);
        if (m>0 && sa && sb) angle=dmath::acos(std::min(1.,std::max(-1.,(a==b?1:-1)*dot(xa,xb)/m)));
        // Where a side has shrunk to a point: the normal just beside it.
        if (!(norm(n)>1e-9*(dot(xa,xa)+dot(xb,xb)))) {
            q.at(.999*a+.0005,.999*b+.0005,x,&xa,&xb);
            n=cross(xa,xb);
            angle=.5*pi;
        }
    }
    const double l=norm(n);
    return l>0?angle/l:0;
}
}

BodyCover::BodyCover(const ContactComplex& c,double flat,double finest,int count,const PatchOptions& o):motion_(c.motion) {
    // The solid at rest: its patches in the first position, back in its own frame.
    std::vector<ContactRegion> regions=c.covered;
    for (const auto& r:c.regions) if (r.kind==ContactRegion::first) regions.push_back(r);
    patches_=make_patches(c,regions,o);
    const auto& m=c.moments.front();
    for (auto& q:patches_) {
        for (P& x:q.c) x={dot(m.A.x,x),dot(m.A.y,x),dot(m.A.z,x)};
        q.c[0]=q.c[0]-P{dot(m.A.x,m.b),dot(m.A.y,m.b),dot(m.A.z,m.b)};
    }
    Flat list=triangles(patches_,flat);
    for (const auto& [patch,corner]:list.origin) origin_.push_back({patch,corner});
    deviation_=list.deviation+1e-6;
    deviations_=std::move(list.each);
    field_=std::make_unique<const DistanceField>(std::move(list.list),deviation_,finest);
    from_=c.motion.from; step_=(c.motion.until-from_)/count;
    poses_.resize(std::size_t(count)+1);
    std::vector<std::array<double,2>> speed(poses_.size());
    threads::for_all(poses_.size(),[&](std::size_t i) {
        const auto t=c.motion.velocity(time(int(i)));
        poses_[i]={t.A.x,t.A.y,t.A.z,t.b};
        speed[i]={norm(t.w),norm(t.v)};
    });
    for (const auto& s:speed) { turn_=std::max(turn_,s[0]); shift_=std::max(shift_,s[1]); }
    size_=norm(field_->hi-field_->lo);
    // The motion is analytic: between two poses a derivative changes by about the turn between them, a thousandth of a radian.
    std::vector<BodyMotion::Moment> moment(poses_.size());
    threads::for_all(moment.size(),[&](std::size_t i) { moment[i]=c.motion(time(int(i))); });
    const auto grow=[](double& a,double b) { a=std::max(a,b); };
    for (std::size_t i=0;i<moment.size();++i) {
        const auto& t=moment[i];
        grow(most_.w,norm(t.w)); grow(most_.v,norm(t.v)); grow(most_.dw,norm(t.dw)); grow(most_.dv,norm(t.dv)); grow(most_.b,norm(t.b));
        if (i==0) continue;
        grow(most_.ddw,norm(t.dw-moment[i-1].dw)/step_);
        grow(most_.ddv,norm(t.dv-moment[i-1].dv)/step_);
    }
    const double margin=1.01+most_.w*step_;
    for (double* a:{&most_.w,&most_.v,&most_.dw,&most_.dv,&most_.ddw,&most_.ddv,&most_.b}) *a*=margin;
}
// The path p of the point has p1 = -(w x p + v), so its third derivative is -(ddw x p + 2 dw x p1 + w x p2 + ddv).
double BodyCover::jerk(P x) const {
    const double p=norm(x)+most_.b,p1=most_.w*p+most_.v,p2=most_.dw*p+most_.w*p1+most_.dv;
    return most_.ddw*p+2*most_.dw*p1+most_.w*p2+most_.ddv;
}
namespace {
// How long the path q + q1 s + q2 s^2/2, off by at most jerk s^3/6, certainly stays within r of the origin, at most `longest`. The square of its
// distance is a polynomial of degree 4: it stays below the largest of its coefficients in the Bernstein basis.
double stays(P q,P q1,P q2,double jerk,double r,double longest) {
    const double a[5]={dot(q,q),2*dot(q,q1),dot(q1,q1)+dot(q,q2),dot(q1,q2),.25*dot(q2,q2)};
    const double room=r*r-a[0];
    if (!(r>0) || !(room>0)) return 0;
    // The first guess leaves out what is of the third degree and more.
    const double c=std::max(a[2],0.),root=instr::sqrt(a[1]*a[1]+4*c*room);
    double s=a[1]>=0?2*room/std::max(a[1]+root,1e-300):c>0?(root-a[1])/(2*c):longest;
    s=std::min(s,longest);
    for (int k=0;k<200;++k,s*=.8) {
        const double left=r-jerk*s*s*s/6;
        if (!(left>0)) continue;
        const double b1=a[1]*s,b2=a[2]*s*s,b3=a[3]*s*s*s,b4=a[4]*s*s*s*s,most=left*left-a[0];
        if (std::max({0.,b1/4,b1/2+b2/6,.75*b1+.5*b2+.25*b3,b1+b2+b3+b4})<=most) return s;
    }
    return 0;
}
}
BodyCover::Clear BodyCover::clear(P x,P outward,double slack) const {
    Clear r;
    const double until=time(int(poses_.size())-1),third=jerk(x),large=size_;
    std::array<double,2> radius{.25*large,.25*large};  // of the balls in either direction, as large as they were at the last stop
    double t=from_,last=from_,before=from_,after=until;     // the stops around the nearest one
    int near=-1,other=-1;
    P up;
    const auto meet=[&](double d,double at) {
        if (d<r.least) { r.least=d; r.when=at; before=last; after=until; }
        else if (after==until) after=at;
        last=at;
    };
    for (;r.stops<200000;++r.stops) {
        const auto m=motion_(t);
        const P p=m.body(x),v=m.speed(p),p1=v*-1.,p2=cross(m.w,v)-m.change(p);
        const auto far=field_->at(p);
        const double left=until-t;
        double step=0;
        if (far.low>.05*large) step=stays({},p1,p2,third,far.low,left);
        else {
            const double d=distance(p,near,&up);
            meet(d,t);
            if (d< -slack) { r.end=Clear::inside; return r; }
            step=stays({},p1,p2,third,d+slack,left);
            // A ball that touches the solid where it is nearest: in it the point may move along the surface. Where they touch the direction of the
            // nearest point says little, and on an edge there are many.
            for (int way=0;way<(instr::abs(d)<10*slack?2:1);++way) {
                const P n=way?m.A.back(outward):up;
                double& R=radius[std::size_t(way)];
                double most=0;
                for (int k=0;k<8;++k) {
                    const double free=distance(p+n*R,other),s=stays(n*-R,p1,p2,third,free+slack,left);
                    if (s<most) break;                     // it was better with the last one
                    most=s;
                    if (free>R+d-.1*(d+slack)) { R=std::min(2*R,large); break; }
                    R=std::max(R/3,.1*slack);
                }
                step=std::max(step,most);
            }
        }
        if (step>=left) {
            meet(distance(motion_.place(until).body(x),near),until);
            // Outside all the time is settled. That the solid comes to the point is too, once it was seen within the slack. Else its nearest
            // moment lies between two stops: golden section on the distance, for on an edge its direction jumps.
            constexpr double part=.6180339887498949;
            const auto at=[&](double s) {
                const double d=distance(motion_.place(s).body(x),near);
                if (d<r.least) { r.least=d; r.when=s; }
                return d;
            };
            double a=after-part*(after-before),b=before+part*(after-before),da=at(a),db=at(b);
            for (int k=0;k<48 && r.least>slack;++k) {
                if (da<db) { after=b; b=a; db=da; a=after-part*(after-before); da=at(a); }
                else { before=a; a=b; da=db; b=before+part*(after-before); db=at(b); }
            }
            r.end=r.least< -slack?Clear::inside:Clear::proven;
            return r;
        }
        if (!(t+step>t)) return r;
        t+=step;
    }
    return r;
}
bool BodyCover::away(P x,double r,double& met) const {
    const double until=time(int(poses_.size())-1);
    int near=-1;
    // The triangles bound the distance from below. They have no side, but need none: from a place outside, a path shorter than the distance to
    // the surface stays outside.
    const auto least=[&](P p) { return field_->distance(p,near)-deviation_-r; };
    if (met>from_ && least(motion_.place(met).body(x))<0) return false;
    if (field_->at(motion_.place(from_).body(x)).low<r && distance(motion_.place(from_).body(x),near)<r) { met=from_; return false; }
    for (double t=from_;;) {
        const P p=motion_.place(t).body(x);
        double free=field_->at(p).low-r;
        if (free<r) free=least(p);
        if (free<0) { met=t; return false; }
        // At least a hundredth of r further, so what stays free between two moments is a ball of 0.99 r. As in pose(), the speed is bounded.
        free=std::max(free,.01*r);
        const double quick=free/(turn_*norm(p)+shift_);
        t+=free/(turn_*(norm(p)+shift_*quick)+shift_);
        if (t>=until) return least(motion_.place(until).body(x))>=0;
    }
}
box_tree::Box BodyCover::reach() const {
    const P middle=(field_->lo+field_->hi)*.5;
    const double radius=.5*norm(field_->hi-field_->lo);
    const P r{radius,radius,radius};
    box_tree::Box all;
    for (const Pose& p:poses_) {
        const P c=p.b+p.x*middle.x+p.y*middle.y+p.z*middle.z;
        all.take(c-r); all.take(c+r);
    }
    return all;
}
int BodyCover::pose(P x,double deeper,Search& w) const {
    double least=1e300;
    auto need=[&](int i,P& p) {                        // how far the point still is from that depth, at least; negative: it is there
        p=body(x,poses_[std::size_t(i)]);
        const auto b=field_->at(p);
        if (b.high<least) { least=b.high; w.deepest=i; }
        return b.high< -deeper?-1.:std::max(0.,b.low+deeper);
    };
    // The bounds leave some of the depth: at the best pose the triangles say it.
    auto deep=[&](int i) {
        if (!w.triangles || i<0) return false;
        const P p=body(x,poses_[std::size_t(i)]);
        const auto b=field_->at(p);
        return b.high<0 && b.low< -deeper && field_->distance(p,w.triangle)-deviation_>deeper;
    };
    P p;
    const int guess=w.deepest;
    if (w.near>=0 && need(w.near,p)<0) return w.near;
    if (guess>=0 && guess!=w.near && need(guess,p)<0) return w.near=guess;
    const int before=w.deepest;
    if (deep(before)) return w.near=before;
    for (int i=0;i<int(poses_.size());) {
        const double s=need(i,p);
        if (s<0) return w.near=i;
        // |p| grows no faster than the origin moves, so the speed |w x p + v| is bounded over the step.
        const double quick=s/(turn_*norm(p)+shift_),dt=s/(turn_*(norm(p)+shift_*quick)+shift_);
        i+=std::max(1,int(dt/step_));
    }
    if (w.deepest!=before && deep(w.deepest)) return w.near=w.deepest;
    return -1;
}
template<class F> bool BodyCover::covered(const std::function<P(double,double)>& piece,double smallest,bool triangles,const F& deeper) const {
    struct Part { double a0,a1,b0,b1; std::array<P,4> corner; int deepest; };
    Search w;
    w.triangles=triangles;
    std::vector<Part> todo{{0,1,0,1,{piece(0,0),piece(1,0),piece(1,1),piece(0,1)},-1}};
    while (!todo.empty()) {
        const Part q=todo.back();
        todo.pop_back();
        w.deepest=q.deepest;
        const double am=.5*(q.a0+q.a1),bm=.5*(q.b0+q.b1);
        const P m=piece(am,bm);
        double r=0;
        for (P c:q.corner) r=std::max(r,norm(c-m));
        // The part bulges less than a tenth of its radius beyond the corners, or its middle would not see them that way.
        const P bulge=m-(q.corner[0]+q.corner[1]+q.corner[2]+q.corner[3])*.25;
        r+=2*norm(bulge)+.05*r;
        // The farther than r from the surface the better, but less than `smallest` never helps, not even after dividing.
        if (r>smallest && !deeper(m,smallest,w)) return false;
        if (deeper(m,r,w)) continue;
        if (r<=smallest) return false;
        const int best=w.deepest;                      // probably also the best one for its parts
        const P low=piece(am,q.b0),high=piece(am,q.b1),left=piece(q.a0,bm),right=piece(q.a1,bm);
        todo.push_back({q.a0,am,q.b0,bm,{q.corner[0],low,m,left},best});
        todo.push_back({am,q.a1,q.b0,bm,{low,q.corner[1],right,m},best});
        todo.push_back({am,q.a1,bm,q.b1,{m,right,q.corner[2],high},best});
        todo.push_back({q.a0,am,bm,q.b1,{left,m,high,q.corner[3]},best});
    }
    return true;
}
bool BodyCover::contains(const std::function<P(double,double)>& piece,double smallest) const {
    return covered(piece,smallest,false,[&](P x,double r,Search& w) { return pose(x,r,w)>=0; });
}
bool BodyCover::contains_exactly(const std::function<P(double,double)>& piece,double smallest) const {
    // The bounds first: they are far cheaper, and for large pieces the exact depth hardly ever says more.
    return covered(piece,smallest,true,[&](P x,double r,Search& w) {
        if (pose(x,r,w)>=0) return true;
        double when=w.deepest<0?std::numeric_limits<double>::quiet_NaN():time(w.deepest);
        return r<=2*smallest && depth(x,r,&when,64)< -r;
    });
}
// On an edge or in a vertex several patches share the foot point. The side then follows from the sum of their unit normals, each weighted
// by the angle its patch takes up there (Baerentzen and Aanaes 2005); a single one of them can point the wrong way.
double BodyCover::distance(P p,int& near,P* up) const {
    // The nearest point of the solid lies on a patch with a triangle at most this much farther away than the nearest one.
    std::vector<std::pair<int,double>> close;
    close.reserve(64);
    field_->distance(p,near,2*deviation_,close);
    struct Best { int patch,triangle; double d; };     // by patch; of triangles just as near the first one
    std::vector<Best> list;
    for (const auto& [i,e]:close) {
        const int patch=origin_[std::size_t(i)].patch;
        const auto it=std::lower_bound(list.begin(),list.end(),patch,[](const Best& b,int q) { return b.patch<q; });
        if (it==list.end() || it->patch!=patch) list.insert(it,{patch,i,e});
        else if (e<it->d || (e==it->d && i<it->triangle)) { it->triangle=i; it->d=e; }
    }
    struct Foot { P x,n; double d=1e300,a=0,b=0; };
    auto on=[&](int patch,P to,double a,double b) {
        const ContactPatch& q=patches_[std::size_t(patch)];
        Foot f;
        f.d=foot(q,to,a,b,f.x,f.n);
        f.n=f.n*corner_weight(q,a,b,f.n);
        f.a=a; f.b=b;
        return f;
    };
    // First on the patch of the nearest triangle. One that its triangles keep farther away than the nearest foot, by more than the nearest
    // points of two patches may differ, says nothing: its foot stays away.
    std::vector<Foot> feet(list.size());
    constexpr double same=1e-6;
    double least=1e300;
    const auto land=[&](std::size_t i) {
        const Best& w=list[i];
        const auto& c=origin_[std::size_t(w.triangle)].corner;
        const auto [v,u]=field_->place(p,w.triangle);
        feet[i]=on(w.patch,p,std::clamp(c[0][0]+v*(c[1][0]-c[0][0])+u*(c[2][0]-c[0][0]),0.,1.),std::clamp(c[0][1]+v*(c[1][1]-c[0][1])+u*(c[2][1]-c[0][1]),0.,1.));
        least=std::min(least,feet[i].d);
    };
    const auto by=[](const auto& a,const auto& b) { return a.d<b.d; };
    const auto first=std::size_t(std::min_element(list.begin(),list.end(),by)-list.begin());
    land(first);
    for (std::size_t i=0;i<list.size();++i) if (i!=first && list[i].d-deviations_[std::size_t(list[i].patch)]<=least+2*same) land(i);
    const auto best=std::size_t(std::min_element(feet.begin(),feet.end(),by)-feet.begin());
    const Foot& f=feet.at(best);
    P n;
    const bool side=f.a==0 || f.a==1 || f.b==0 || f.b==1;
    for (std::size_t i=0;i<feet.size();++i) {
        const Foot& g=feet[i];
        if (g.d>f.d+same) continue;
        if (norm(g.x-f.x)<same) { n=n+g.n; continue; }
        // The foot on the patch beside it may have left the common side already; what counts is its normal in the nearest point.
        if (!side) continue;
        const Foot there=on(list[i].patch,f.x,g.a,g.b);
        if (there.d<same) n=n+there.n;
    }
    const bool inside=dot(p-f.x,n)<0;
    if (up) *up=f.d>1e-7?(p-f.x)*((inside?-1:1)/f.d):n/std::max(norm(n),1e-300);
    return inside?-f.d:f.d;
}
// Far from the solid the bounds of the field set the steps, nearer by the triangles. Close to it the distance itself does, together with its
// rate: that is the speed of the point along the direction in which the distance grows. A lowest place lies only where the rate changes sign
// from negative to positive. Where values and rates at two moments fit one parabola that is one valley, but not always a smooth one: while
// a convex edge passes by, the depth is the larger of two distances, a V with the same values and rates at its ends as a parabola and twice
// its drop. So the valley counts as deep as the point where the two tangents meet, below which no convex course comes.
double BodyCover::depth(P x,double enough,double* when,int longest) const {
    struct State { double t,d,rate; };
    const int n=int(poses_.size())-1;
    const double fine=1e-3*enough;                     // accuracy of a lowest value
    int near=-1;
    double lowest=0;
    auto state=[&](double t) {
        const auto m=motion_.velocity(t);
        const P p=m.body(x);
        P up;
        State s{t,distance(p,near,&up),0};
        s.rate=-dot(up,m.speed(p));
        lowest=std::min(lowest,s.d);
        if (when && s.d< -enough) *when=t;
        return s;
    };
    if (when && *when>=from_ && *when<=time(n)) {
        // Mostly the bounds of the field say enough.
        const auto b=field_->at(motion_.place(*when).body(x));
        if (b.high< -enough) return b.high;
        if (!(b.low>=0) && state(*when).d< -enough) return lowest;
    }
    // How deep a valley between a falling and a rising moment can be: where the two tangents meet.
    auto meet=[](const State& a,const State& b) { return a.d+a.rate*(a.d-b.d+b.rate*(b.t-a.t))/(b.rate-a.rate); };
    // Its lowest place: secant steps on the rate, and halving now and then for a kink.
    auto settle=[&](State a,State b) {
        for (int k=0;k<60 && !(lowest< -enough);++k) {
            const double w=b.t-a.t,bend=(b.rate-a.rate)/w;
            if (meet(a,b)>=std::min(a.d,b.d)-fine || !(w>1e-15*(1+instr::abs(a.t)))) return;
            const double c=k%4==3?.5*w:std::min(std::max(-a.rate/bend,.01*w),.99*w);
            const State s=state(a.t+c);
            (s.rate<0?a:b)=s;
        }
    };
    // Between two moments; false if they had to be taken apart.
    auto between=[&](auto&& self,const State& a,const State& b)->bool {
        if (lowest< -enough) return true;
        const double w=b.t-a.t,off=instr::abs(b.d-a.d-.5*(a.rate+b.rate)*w),most=.5*(instr::abs(a.rate)+instr::abs(b.rate))*w;
        if (off>.05*most+fine && w>step_/8) {
            const State c=state(.5*(a.t+b.t));
            self(self,a,c);
            self(self,c,b);
            return false;
        }
        if (a.rate<0 && b.rate>0) {
            if (!(meet(a,b)>2*off+fine)) settle(a,b);
        }
        return true;
    };
    bool outside=false;                                // at the pose before, by more than the point moves up to this one
    for (int i=0;i<=n;) {
        const P p=body(x,poses_[std::size_t(i)]);
        const auto r=field_->at(p);
        if (r.high< -enough) {
            if (when) *when=time(i);
            return r.high;
        }
        const double speed=turn_*norm(p)+shift_,close=4*step_*speed;
        double s=r.low;
        if (s<close && outside) s=field_->distance(p,near)-deviation_;
        if (s>=close) {
            const double dt=s/(turn_*(norm(p)+shift_*s/speed)+shift_);
            i+=std::max(1,int(dt/step_));
            outside=true;
            continue;
        }
        State a=state(time(i));
        int stride=std::min(8,longest);
        do {
            if (lowest< -enough) return lowest;
            if (i==n) return lowest;
            const int j=std::min(n,i+stride);
            const State b=state(time(j));
            stride=between(between,a,b)?std::min(2*stride,longest):std::min(8,longest);
            i=j; a=b;
        } while (!(a.d>1.5*close && a.rate>0));
        outside=true;
    }
    return lowest;
}
}
