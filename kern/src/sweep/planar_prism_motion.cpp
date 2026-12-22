// Planar rigid motions of a polygonal prism. In the plane the vertices give their track, the sides their envelope
// n.v=0. A visibility check in the co-moving frame also removes the pieces of the characteristic curves covered by
// other positions.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
struct XY {
    double x=0,y=0;
    XY operator+(XY q) const {return {x+q.x,y+q.y};}
    XY operator-(XY q) const {return {x-q.x,y-q.y};}
    XY operator*(double k) const {return {k*x,k*y};}
    XY left() const {return {-y,x};}
    XY rotate(XY q) const {return {x*q.x-y*q.y,y*q.x+x*q.y};}
    double length() const {return dmath::hypot(x,y);}
};
XY point(const Json& p){return {p[0].num(),p[1].num()};}
XY direction(double t){return {dmath::cos(t),dmath::sin(t)};}
double det(XY p,XY q){return p.x*q.y-p.y*q.x;}
double in(XY p,XY q){return p.x*q.x+p.y*q.y;}

struct Position {
    XY o,ex{1,0},v; // v is the velocity of the origin in local coordinates
    double w=0;
    XY world(XY p) const {return o+ex.rotate(p);}
    XY local(XY p) const {return XY{ex.x,-ex.y}.rotate(p-o);}
    XY speed(XY p) const {return v+p.left()*w;}
};

using Track=std::function<Position(double)>;
using Profile=std::vector<XY>;
using Branch=std::function<XY(double)>;
using Times=std::vector<double>;

Track motion(const Json& path,int& steps) {
    if (is_kind(path,"bezier_tangent")) {
        const auto& cp=path[1];
        if (cp.size()!=4) refuse("face path requires a cubic Bézier curve");
        XY p=point(cp[0]),q=point(cp[1]),r=point(cp[2]),s=point(cp[3]);
        XY a=(q-p)*3,b=(r-q*2+p)*3,c=s-r*3+q*3-p;
        return [=](double t){
            XY o=p+(a+(b+c*t)*t)*t;
            XY d=a+(b*2+c*(3*t))*t,dd=b*2+c*(6*t);
            double l=d.length();
            if (!(l>1e-10)) refuse("tangent undetermined on the face path");
            return Position{o,d*(1/l),{l,0},det(d,dd)/(l*l)};
        };
    }
    double t0=path[0].num()*PI/180,dt=path[1].num()*PI/180-t0;
    struct Step {XY p; double w;};
    std::vector<Step> row;
    double rotation=0;
    for (size_t i=2;i<path.size();++i) {
        auto& op=path[i];
        if (is_kind(op,"rotate") && op[2].num()!=0) {
            rotation+=instr::abs(dt*op[2].num());
            row.push_back({point(op[1]),op[2].num()});
        } else if (is_kind(op,"translate_per_radian")) row.push_back({point(op[1]),0});
        else refuse("unknown or stationary planar motion");
    }
    if (!(rotation>0 && rotation<64*PI)) refuse("face path without rotation or with too many turns");
    steps=std::max(steps,int(std::ceil(12*rotation)));
    return [=](double u){
        double t=t0+dt*u;
        Position s;
        XY derived;
        for (auto k:row) {
            if (k.w!=0) {
                XY a=direction(k.w*t);
                s.o=k.p+a.rotate(s.o-k.p);
                s.ex=a.rotate(s.ex);
                s.w+=dt*k.w;
                derived=a.rotate(derived)+(s.o-k.p).left()*(k.w*dt);
            } else {
                s.o=s.o+k.p*t;
                derived=derived+k.p*dt;
            }
        }
        s.v=XY{s.ex.x,-s.ex.y}.rotate(derived);
        return s;
    };
}

template<class F> double zero(double a,double b,F f) {
    bool sign=f(a)<0;
    for (int j=0;j<52;++j) {
        double t=(a+b)/2;
        if ((f(t)<0)==sign) a=t; else b=t;
    }
    return (a+b)/2;
}
template<class F> void split(Times& knots,int n,F f) {
    double left=f(0);
    for (int i=1;i<=n;++i) {
        double b=double(i)/n,a=double(i-1)/n,right=f(b);
        if (left*right<0) knots.push_back(zero(a,b,f));
        if (right==0 && left!=0) knots.push_back(b);
        left=right;
    }
}
void orders(Times& k) {
    std::stable_sort(k.begin(),k.end());
    k.erase(std::unique(k.begin(),k.end(),[](double a,double b){return b-a<1e-9;}),k.end());
}

// At every contact with a vertex either the side or the vertex track switches. The contact parameter on the line p+u*e
// can be solved linearly.
std::vector<Branch> candidates(const Profile& p,Track track,int n) {
    std::vector<Branch> out;
    auto append=[&](Branch f,double a,double b){
        if (instr::abs(a-b)>1e-10) out.push_back([=](double t){return f(a+t*(b-a));});
    };
    bool closed=true;
    for (auto v:p) {
        auto q=track(0).world(v);
        if (std::none_of(p.begin(),p.end(),[&](XY x){return (track(1).world(x)-q).length()<1e-10;})) closed=false;
    }
    for (size_t i=0;i<p.size();++i) {
        XY a=p[i],e=p[(i+1)%p.size()]-a,g=a-p[(i+p.size()-1)%p.size()];
        if (e.length()<1e-9) refuse("coincident vertices of the cutting prism");
        auto transverse=[=](XY v,XY q,double t){return det(v,track(t).speed(q));};
        auto contact=[=](double t){
            auto s=track(t);
            if (e.y==0 && s.v.y==0) return -a.x/e.x;
            if (s.w==0) return 1e30;
            return -det(e,s.speed(a))/(s.w*in(e,e));
        };
        Times k{0,1};
        split(k,n,[&](double t){return transverse(e,a,t);});
        split(k,n,[&](double t){return transverse(e,a+e,t);});
        split(k,n,[&](double t){return transverse(g,a,t);});
        orders(k);
        for (size_t j=1;j<k.size();++j) {
            double l=k[j-1],r=k[j],t=(l+r)/2;
            if (det(g,e)>0 && transverse(g,a,t)*transverse(e,a,t)<0) {
                bool pos=transverse(g,a,t)>0;
                append([=](double z){return track(z).world(a);},pos?l:r,pos?r:l);
            }
            if (contact(t)>0 && contact(t)<1) {
                auto f=[=](double z){return track(z).world(a+e*contact(z));};
                auto sense=[&](double z){return in(track(z).ex.rotate(e),f(z+1e-6)-f(z-1e-6));};
                // A turning point of the envelope splits the branch.
                Times h{0,1};
                split(h,20,[&](double u){return sense(l+u*(r-l));});
                orders(h);
                for (size_t m=1;m<h.size();++m) {
                    double x=l+h[m-1]*(r-l),y=l+h[m]*(r-l);
                    if (sense((x+y)/2)<0) std::swap(x,y);
                    append(f,x,y);
                }
            }
        }
        if (!closed) for (double t:{0.,1.}) {
            Times h{0,1};
            double c=contact(t);
            if (c>0 && c<1) h={0,c,1};
            for (size_t j=1;j<h.size();++j) {
                double z=(h[j-1]+h[j])/2;
                if ((1-2*t)*transverse(e,a+e*z,t)>0)
                    append([=](double u){return track(t).world(a+e*u);},h[j-1],h[j]);
            }
        }
    }
    return out;
}

// Check whether q lies inside the profile in another position. The pulled-back track has derivative -v(q). Split the
// distance to every supporting line where that derivative is parallel to the side. A transverse crossing inside a side
// implies an open interval inside the profile.
struct Cover {
    Track track;
    Profile p;
    std::vector<Position> series;
    Cover(Track b,Profile profile,int n):track(b),p(profile) {
        for (int i=0;i<=n;++i) series.push_back(track(double(i)/n));
    }
    bool inner(XY q) const {
        bool right=false;
        for (size_t i=0;i<p.size();++i) {
            XY a=p[i],b=p[(i+1)%p.size()],e=b-a;
            if (instr::abs(det(e,q-a))<1e-10*e.length() && in(q-a,q-b)<=1e-10) return false;
            if ((a.y>q.y)!=(b.y>q.y) && a.x+(q.y-a.y)*e.x/e.y>q.x) right=!right;
        }
        return right;
    }
    bool covered(XY q) const {
        for (auto& s:series) if (inner(s.local(q))) return true;
        for (size_t i=0;i<p.size();++i) {
            XY a=p[i],e=p[(i+1)%p.size()]-a;
            auto h=[&](double t){return det(e,track(t).local(q)-a);};
            auto v=[&](Position s){return det(e,s.speed(s.local(q)));};
            auto f=[&](double t){return v(track(t));};
            double l=0,vl=v(series.front()),hl=h(0),tol=1e-10*e.length();
            for (size_t k=1;k<series.size();++k) {
                double vr=v(series[k]),t=double(k)/(series.size()-1);
                if (vl*vr<=0 || k+1==series.size()) {
                    double r=vl*vr<0?zero(double(k-1)/(series.size()-1),t,f):t;
                    for (int j=0;j<2;++j) {
                        if (j==1 && (k+1!=series.size() || r==t)) break;
                        if (j==1) r=t;
                        double hr=h(r);
                        if ((hl>tol && hr<-tol) || (hl<-tol && hr>tol)) {
                            double z=zero(l,r,h);
                            double u=in(e,track(z).local(q)-a)/in(e,e);
                            if (u>1e-9 && u<1-1e-9) return true;
                        }
                        l=r; hl=hr;
                    }
                }
                vl=vr;
            }
        }
        return false;
    }
};

// Crossings of the candidate arcs. The chords give starting values for Newton. The solution is checked on both curves.
std::vector<Times> crossings(const std::vector<Branch>& branch,int n) {
    struct Chord {
        size_t i;
        int j;
        XY p,d;
        double xmin,xmax,ymin,ymax;
    };
    std::vector<Chord> list;
    std::vector<Times> knots(branch.size(),{0,1});
    for (size_t i=0;i<branch.size();++i) {
        XY p=branch[i](0);
        for (int j=0;j<n;++j) {
            XY q=branch[i](double(j+1)/n);
            list.push_back({i,j,p,q-p,std::min(p.x,q.x),std::max(p.x,q.x),std::min(p.y,q.y),std::max(p.y,q.y)});
            p=q;
        }
    }
    std::stable_sort(list.begin(),list.end(),[](auto& a,auto& b){return a.xmin<b.xmin;});
    auto derived=[](const Branch& f,double t){return (f(t+1e-6)-f(t-1e-6))*5e5;};
    for (size_t i=0;i<list.size();++i) for (size_t j=i+1;j<list.size();++j) {
        auto& a=list[i]; auto& b=list[j];
        if (b.xmin>a.xmax) break;
        if (a.ymax<b.ymin || b.ymax<a.ymin || (a.i==b.i && instr::abs(a.j-b.j)<2)) continue;
        double d=det(a.d,b.d);
        if (instr::abs(d)<1e-16) continue;
        double x=det(b.p-a.p,b.d)/d,y=det(b.p-a.p,a.d)/d;
        if (x<0 || x>1 || y<0 || y>1) continue;
        x=(a.j+x)/n; y=(b.j+y)/n;
        auto& f=branch[a.i]; auto& g=branch[b.i];
        for (int k=0;k<16;++k) {
            XY e=g(y)-f(x);
            if (e.length()<1e-13) break;
            XY df=derived(f,x),dg=derived(g,y);
            d=det(df,dg);
            if (instr::abs(d)<1e-13) break;
            x+=det(e,dg)/d; y+=det(e,df)/d;
            if (x<-.01 || x>1.01 || y<-.01 || y>1.01) break;
        }
        if (x<0 || x>1 || y<0 || y>1 || (g(y)-f(x)).length()>1e-10) continue;
        if ((f(x)-f(0)).length()>2e-8 && (f(x)-f(1)).length()>2e-8) knots[a.i].push_back(x);
        if ((g(y)-g(0)).length()>2e-8 && (g(y)-g(1)).length()>2e-8) knots[b.i].push_back(y);
    }
    for (auto& k:knots) orders(k);
    return knots;
}

using Branches=std::vector<Branch>;
std::vector<Branches> perimeter(Branches branch,const Cover& cover,XY center,double radius) {
    const size_t cutter=branch.size();
    if (radius>0) for (int i=0;i<2;++i)
        branch.push_back([=](double u){return center+direction(PI*(i+u))*radius;});
    auto node=crossings(branch,96);
    Branches edge;
    for (size_t i=0;i<branch.size();++i) {
        const auto& k=node[i];
        Branch f=branch[i];
        auto visible=[&](double u){
            XY q=f(u);
            return !(i<cutter && radius>0 && (q-center).length()>radius) && !cover.covered(q);
        };
        for (size_t j=1;j<k.size();++j) {
            double a=k[j-1],b=k[j];
            bool keep=visible((a+b)/2);
            if (keep!=visible(a+.2*(b-a)) || keep!=visible(a+.8*(b-a)))
                refuse("uncertain visibility bound on the face path");
            if (!keep) continue;
            if (i<cutter && radius>0) std::swap(a,b);
            edge.push_back([=](double t){return f(a+(b-a)*t);});
        }
    }
    std::vector<Branches> loops;
    while (!edge.empty()) {
        loops.push_back({edge.back()}); edge.pop_back();
        auto& loop=loops.back();
        while ((loop.back()(1)-loop.front()(0)).length()>1e-8) {
            auto it=std::find_if(edge.begin(),edge.end(),[&](auto& f){return (f(0)-loop.back()(1)).length()<1e-8;});
            if (it==edge.end()) refuse("open contact loop on the face path");
            loop.push_back(*it); edge.erase(it);
        }
    }
    return loops;
}

// A line or a circle in the plane gives a plane or a cylinder respectively. The curved part of the other ruled
// surfaces is fitted on the real track.
Surface surface(Curve f,V3 n) {
    V3 p=f(0),u=f(.5)-p,v=f(1)-p,w=cross(u,v);
    auto past=[&](auto error){
        for (int i=0;i<40;++i) if (!(error(f((i+.5)/40))<1e-10)) return false;
        return true;
    };
    if (past([&](V3 q){return norm(cross(q-p,v))/norm(v);})) return flat();
    if (norm(w)>1e-10) {
        V3 c=p+(.5/dot(w,w))*(dot(u,u)*cross(v,w)+dot(v,v)*cross(w,u));
        double r=norm(p-c);
        if (past([&](V3 q){return instr::abs(norm(q-c)-r);})) return cylinder(c,n,r);
    }
    return {};
}

} // namespace

void face_path(Shell& s,const Json& o) {
    const auto& g=*o.field("tool");
    const auto& path=(*o.field("motion"))[1];
    const auto* w=o.field("workpiece");
    bool transverse=is_kind(g,"extruded_y"),pocket=w && is_kind(*w,"cuboid");
    auto place=[=](XY p,double z){return transverse?V3{p.x,-z,p.y}:V3{p.x,p.y,z};};
    V3 n=place({},1);
    Profile profile;
    double lo,hi;
    if (is_kind(g,"cuboid") && g.size()==3) {
        XY a=point(g[1]),b=point(g[2]);
        profile={a,{b.x,a.y},b,{a.x,b.y}};
        lo=g[1][2].num(); hi=g[2][2].num();
    } else if (transverse || is_kind(g,"extruded_z")) {
        lo=transverse?-g[2].num():g[1].num(); hi=transverse?-g[1].num():g[2].num();
        for (auto& v:g[3].a) profile.push_back(point(v));
    } else refuse("face path requires a prism");
    double sense=0;
    for (size_t i=0;i<profile.size();++i) sense+=det(profile[i],profile[(i+1)%profile.size()]);
    if (!(sense>0 && profile.size()>=3 && hi>lo)) refuse("prism requires a positive section and height");
    XY c;
    double r=0;
    V3 lower{},upper{};
    if (pocket) {
        lower=(*w)[1].v3();upper=(*w)[2].v3();
        if (transverse || !(lower[2]<lo && lo<upper[2] && upper[2]<hi))
            refuse("face path requires a plunge into the top of the box");
        hi=upper[2];
    } else if (w) {
        if (!is_kind(*w,"cylinder")) refuse("face path requires a cylindrical workpiece");
        V3 a=(*w)[1].v3(),b=(*w)[2].v3();
        c={a[0],transverse?a[2]:a[1]}; r=(*w)[3].num();
        double z0=std::min(dot(a,n),dot(b,n)),z1=std::max(dot(a,n),dot(b,n));
        if (!(r>0 && lo<z0 && z0<z1 && z1<hi && norm(cross(n,b-a))<1e-10))
            refuse("cutting prism does not span the workpiece or is slanted");
        lo=z0; hi=z1;
    }
    int steps=72;
    Track track=motion(path,steps);
    auto loops=perimeter(candidates(profile,track,steps),Cover(track,profile,steps),c,r);
    Loop low,high;
    std::vector<Loop> holes0,holes1;
    for (auto& loop:loops) {
        Loop l,h;
        double z=0;
        XY p=loop.front()(0);
        for (auto f:loop) {
            for (int i=0;i<48;++i) {
                auto q=f(i/48.);
                if (pocket && !(lower[0]<q.x && q.x<upper[0] && lower[1]<q.y && q.y<upper[1]))
                    refuse("face path runs through the boundary of the box");
                z+=det(q-p,f((i+1)/48.)-p);
            }
            auto base=[=](double u){return place(f(u),lo);};
            auto wall=[=](double u,double v){return place(f(u),lo+v*(hi-lo));};
            s.piece(wall,surface(base,n),pocket);
            l.push_back(base);h.push_back([=](double u){return wall(u,1);});
        }
        if (z>0) {
            if (!low.empty()) refuse("several outer loops in a planar prism sweep");
            low=l;high=h;
        } else {
            holes0.push_back(around(l));holes1.push_back(h);
        }
    }
    if (low.empty()) refuse("face path without a remaining surface");
    if (!pocket) {
        s.face(around(low),holes0);s.face(high,holes1);
    } else {
        if (!holes0.empty()) refuse("island in a pocket made by the face path");
        s.face(low);
        V3 a=lower,b=upper;
        std::vector<V3> l{a,{b[0],a[1],a[2]},{b[0],b[1],a[2]},{a[0],b[1],a[2]}},h;
        for (auto p:l) h.push_back({p[0],p[1],b[2]});
        s.face(around(poly(l)));
        for (int i=0;i<4;++i) {
            int j=(i+1)%4;
            s.face(poly({l[i],l[j],h[j],h[i]}));
        }
        s.face(poly(h),{around(high)});
    }
}
} // namespace wkern::body_sweep
