// A convex polyhedron under two coupled rotations. In the frame of the solid the velocity is an affine field V(p) = w
// x p + c. On a side face with normal n n.V is affine, so the contact line of the envelope on that face is straight.
// On an edge the envelope touches where the two adjacent faces have an opposite sign of n.V. The closed contact loop
// changes composition when a line passes through a vertex; between two such moments every piece of the loop is a
// smoothly moving line segment and hence a patch. Together with the back in the start position and the front in the
// end position the patches form a closed candidate, which sweep/trim.cpp bounds.
#include "sweep/motion_depth.h"
#include "sweep/trim.h"
#include "sweep/twin_rotation.h"
#include <algorithm>
#include <map>
#include <iostream>
#include <cstdlib>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
struct Polyhedron {
    std::vector<V3> p;
    std::vector<std::vector<int>> face;  // counter-clockwise seen from outside
    std::vector<V3> n;
    std::vector<double> h;
    double size=0;                       // largest coordinate
    std::map<std::pair<int,int>,int> left;  // oriented edge i->j belongs to face
    void close() {
        for(auto& q:p) for(double c:q) size=std::max(size,instr::abs(c));
        for(int f=0;f<int(face.size());++f) {
            auto& v=face[f];
            V3 s{};
            for(size_t i=0;i<v.size();++i) s=s+cross(p[v[i]],p[v[(i+1)%v.size()]]);
            if(!(norm(s)>0)) refuse("polyhedron: degenerate side face");
            n.push_back(unit(s));
            h.push_back(dot(n.back(),p[v[0]]));
            for(size_t i=0;i<v.size();++i) left[{v[i],v[(i+1)%v.size()]}]=f;
        }
        for(auto& [e,f]:left) if(!left.count({e.second,e.first})) refuse("polyhedron: open edge");
        for(int f=0;f<int(face.size());++f) for(size_t i=0;i<p.size();++i)
            if(dot(n[f],p[i])>h[f]+1e-12*(1+instr::abs(h[f]))) refuse("polyhedron not convex");
    }
    double distance(V3 q) const {
        double d=-1e300;
        for(size_t f=0;f<n.size();++f) d=std::max(d,dot(n[f],q)-h[f]);
        return d;
    }
};

// An end point of a piece of the contact loop: on edge i->j a vertex (kind 0 or 1) or the zero of n_face.V along the
// edge (kind 2).
struct End {int i,j,kind,face;};

struct Tumble {
    Polyhedron v;
    Two m;
    double ta,tb;
    // n.V at a point of the solid; V is the velocity field at the moment asked for
    double s(int f,const V3& q,const Speed& V) const {return dot(v.n[f],V(q));}
    // An end point and its time derivative.
    struct Moving {V3 x,dx;};
    Moving moving(const End& e,const Speed& V) const {
        const V3 &p=v.p[e.i],&q=v.p[e.j];
        if(e.kind<2) return {e.kind==0?p:q,{0,0,0}};
        const double a=s(e.face,p,V),b=s(e.face,q,V);
        const double da=dot(v.n[e.face],V.rate(p)),db=dot(v.n[e.face],V.rate(q));
        return {p+(a/(a-b))*(q-p),((a*db-b*da)/((a-b)*(a-b)))*(q-p)};
    }
    V3 point(const End& e,const Speed& V) const {
        if(e.kind<2) return v.p[e.kind==0?e.i:e.j];
        const double a=s(e.face,v.p[e.i],V),b=s(e.face,v.p[e.j],V);
        return v.p[e.i]+(a/(a-b))*(v.p[e.j]-v.p[e.i]);
    }
    // Between two end points at one moment: the piece itself and det(dF/ds, dF/dt, outward) in the frame of the solid,
    // affine in s.
    struct Span {
        Moving p,q;
        Speed V;
        V3 outer;
        double fold(double s) const {
            const V3 x=p.x+s*(q.x-p.x),dx=p.dx+s*(q.dx-p.dx);
            return dot(cross(q.x-p.x,V(x)+dx),outer);
        }
    };
    Span span(const End& e1,const End& e2,double t,const V3& outer) const {
        const Speed V=m.speed(t);
        return {moving(e1,V),moving(e2,V),V,outer};
    }
    // Smallest distance over the whole motion, or a value below `enough` if the depth lies below it.
    static constexpr int N=512;
    std::vector<Two::Inverse> back;   // at ta+(tb-ta)*i/N
    double depth(const V3& x,double enough=-1e300) const {
        const double far=norm(x-m.B)+norm(m.B-m.A),rounding=1e-11*(norm(x)+norm(m.A)+norm(m.B)+v.size);
        const double step=(instr::abs(m.k)*far+instr::abs(m.l)*norm(cross(m.b,x-m.B)))*(tb-ta)/N+rounding;
        const auto s=low_samples<N>([&](int i){return v.distance(back[size_t(i)](x));},step,enough);
        double best=s.lowest;
        if(best<enough) return best;
        for(int i=1;i<N;++i) if(s.f[size_t(i)]<=best+step && s.valley(i)) {
            double lo=ta+(tb-ta)*(i-1)/N,hi=ta+(tb-ta)*(i+1)/N;
            for(int k=0;k<40;++k) {
                double p=(2*lo+hi)/3,q=(lo+2*hi)/3;
                if(v.distance(m.back(p)(x))<v.distance(m.back(q)(x))) hi=q; else lo=p;
            }
            best=std::min(best,v.distance(m.back((lo+hi)/2)(x)));
        }
        return best;
    }
};

std::vector<double> zeros(const std::function<double(double)>& f,double a,double b) {
    std::vector<double> r;
    constexpr int N=2048;
    double prior=f(a);
    for(int i=1;i<=N;++i) {
        double t=a+(b-a)*i/N,t_now=f(t);
        if((prior<0)!=(t_now<0)) {
            double lo=a+(b-a)*(i-1)/N,hi=t;
            bool sign=prior<0;
            for(int k=0;k<80;++k) {
                double m=(lo+hi)/2;
                if((f(m)<0)==sign) lo=m; else hi=m;
            }
            r.push_back((lo+hi)/2);
        }
        prior=t_now;
    }
    return r;
}
}

namespace {
std::shared_ptr<Tumble> read_tumble(Polyhedron v,const Json& bw) {
    if(bw.size()!=5) refuse("tumble requires two axes");
    auto T=std::make_shared<Tumble>();
    T->v=std::move(v);
    T->v.close();
    auto axis=[&](const Json& j,V3& p,V3& r,double& k) {
        p=j[0].v3();
        if(!(norm(j[1].v3())>0)) refuse("tumble: invalid axis");
        r=unit(j[1].v3());
        k=j[2].num();
    };
    axis(bw[3],T->m.A,T->m.a,T->m.k);
    axis(bw[4],T->m.B,T->m.b,T->m.l);
    T->ta=bw[1].num()*PI/180;
    T->tb=bw[2].num()*PI/180;
    if(!(T->ta<T->tb)) refuse("tumble: empty angle interval");
    for(int i=0;i<=T->N;++i) T->back.push_back(T->m.back(T->ta+(T->tb-T->ta)*i/T->N));
    return T;
}

// Size of the swept region from the vertices in all positions.
double sweep_size(const Tumble& tu,V3& lo,V3& hi) {
    lo=tu.v.p[0];hi=lo;
    for(int i=0;i<=64;++i) {
        const auto at=tu.m.at(tu.ta+(tu.tb-tu.ta)*i/64);
        for(auto& q:tu.v.p) {
            const V3 x=at.place(q);
            for(int k=0;k<3;++k){lo[k]=std::min(lo[k],x[k]);hi[k]=std::max(hi[k],x[k]);}
        }
    }
    return norm(hi-lo);
}

// The patches of the envelope of the swept polyhedron, as operand part.
void enveloping(const std::shared_ptr<Tumble>& T,Bounding& b,int part) {
    const Tumble& tu=*T;
    const Polyhedron& v=tu.v;
    const double ta=T->ta,tb=T->tb;
    // moments at which a contact line passes through a vertex
    std::vector<double> t{ta,tb};
    for(int f=0;f<int(v.face.size());++f) for(int q:v.face[f])
        for(double r:zeros([&](double x){return tu.s(f,v.p[q],tu.m.speed(x));},ta,tb)) t.push_back(r);
    // moments at which the contact lines of both faces of an edge meet on that edge
    for(auto& [ij,f]:v.left) {
        auto [i,j]=ij;
        if(i>j) continue;
        int g2=v.left.at({j,i});
        auto psi=[&,i=i,j=j,f=f](double x) {
            const Speed V=tu.m.speed(x);
            return tu.s(f,v.p[i],V)*tu.s(g2,v.p[j],V)-tu.s(f,v.p[j],V)*tu.s(g2,v.p[i],V);
        };
        for(double r:zeros(psi,ta,tb)) {
            const Speed V=tu.m.speed(r);
            double a=tu.s(f,v.p[i],V),c=tu.s(f,v.p[j],V);
            double l=a/(a-c);
            if(l>-.01 && l<1.01) t.push_back(r);
        }
    }
    std::stable_sort(t.begin(),t.end());
    std::vector<double> moments;
    for(double x:t) if(moments.empty() || x-moments.back()>1e-9*(tb-ta)) moments.push_back(x);
    moments.back()=tb;
    // limit the rotation per patch
    std::vector<double> bound{moments[0]};
    double fast=instr::abs(T->m.k)+instr::abs(T->m.l);
    for(size_t i=1;i<moments.size();++i) {
        int n=std::max(1,int(std::ceil((moments[i]-moments[i-1])*fast/.5)));
        for(int j=1;j<=n;++j) bound.push_back(moments[i-1]+(moments[i]-moments[i-1])*j/n);
    }
    bound.back()=tb;
    V3 lo,hi;
    const double S=sweep_size(tu,lo,hi);
    // Fold of a patch: where the contact line across a side face (or along an edge) stands still for a moment and
    // returns, the normal of the patch reverses. In the parameter along the piece det(d/ds, d/dt, outward) is affine.
    bool collect=false;
    std::vector<double> fold_moment;
    auto add_patch=[&](End e1,End e2,double t0,double t1,V3 outer,std::string name) {
        if(collect) {
            // moments at which the fold reaches an end of the piece
            for(double s0:{0.,1.}) {
                auto g=[&](double t){return tu.span(e1,e2,t,outer).fold(s0);};
                constexpr int N=32;
                double prior=g(t0);
                for(int i=1;i<=N;++i) {
                    double ti=t0+(t1-t0)*i/N,t_now=g(ti);
                    if((prior<0)!=(t_now<0) && prior!=0 && t_now!=0) {
                        double l=t0+(t1-t0)*(i-1)/N,r=ti;
                        bool sign=prior<0;
                        for(int k=0;k<60;++k) {double m=(l+r)/2;if((g(m)<0)==sign) l=m; else r=m;}
                        double tv=(l+r)/2;
                        if(tv>t0+1e-9*(tb-ta) && tv<t1-1e-9*(tb-ta)) fold_moment.push_back(tv);
                    }
                    prior=t_now;
                }
            }
            return;
        }
        {
            const auto mid=tu.span(e1,e2,(t0+t1)/2,outer);
            const double j0=mid.fold(0),j1=mid.fold(1);
            if(j0*j1<0) {
                // Two patches on both sides of the fold, each oriented outward.
                auto txt=[](End e){return std::to_string(e.i)+">"+std::to_string(e.j)+"/"+std::to_string(e.kind)+"/"+std::to_string(e.face);};
                for(int flank=0;flank<2;++flank) {
                    bool around=(flank==0?j0:j1)<0;
                    Candidate k;
                    k.part=part;
                    k.name=name+" "+txt(e1)+" "+txt(e2)+(flank?" fold-1":" 0-fold")+" t "+std::to_string(t0*180/PI)+".."+std::to_string(t1*180/PI);
                    k.f=[T,e1,e2,t0,t1,outer,flank,around](double s,double r) {
                        double t=t0+r*(t1-t0);
                        const auto piece=T->span(e1,e2,t,outer);
                        double a0=piece.fold(0),a1=piece.fold(1);
                        // Do not truncate: the continuation outside the domain stays smooth.
                        double sv=a0/(a0-a1);
                        double lo=flank?sv:0,hi=flank?1:sv;
                        if(around) s=1-s;
                        double u=lo+s*(hi-lo);
                        return T->m.at(t).place(piece.p.x+u*(piece.q.x-piece.p.x));
                    };
                    b.patches.push_back(std::move(k));
                }
                return;
            }
        }
        auto field=[&T,t0,t1](End e1,End e2) {
            return [T,e1,e2,t0,t1](double s,double r) {
                double t=t0+r*(t1-t0);
                const Speed V=T->m.speed(t);
                V3 p=T->point(e1,V),q=T->point(e2,V);
                return T->m.at(t).place(p+s*(q-p));
            };
        };
        double tm=(t0+t1)/2;
        constexpr double h=1e-5;
        const auto f=field(e1,e2);
        V3 n=cross(f(.5+h,.5)-f(.5-h,.5),f(.5,.5+h)-f(.5,.5-h));
        if(!(norm(n)>0)) refuse("tumble: stationary piece of the contact loop");
        Candidate k;
        k.part=part;
        if(dot(n,T->m.at(tm).direction(outer))<0) std::swap(e1,e2);
        auto txt=[](End e){return std::to_string(e.i)+">"+std::to_string(e.j)+"/"+std::to_string(e.kind)+"/"+std::to_string(e.face);};
        k.name=name+" "+txt(e1)+" "+txt(e2)+" t "+std::to_string(t0*180/PI)+".."+std::to_string(t1*180/PI);
        k.f=field(e1,e2);
        b.patches.push_back(std::move(k));
    };
    auto all=[&](const std::vector<double>& bound) {
    for(size_t g=0;g+1<bound.size();++g) {
        double t0=bound[g],t1=bound[g+1];
        const Speed V=tu.m.speed((t0+t1)/2);
        // side faces
        for(int f=0;f<int(v.face.size());++f) {
            auto& c=v.face[f];
            std::vector<End> e;
            for(size_t i=0;i<c.size();++i) {
                int p=c[i],q=c[(i+1)%c.size()];
                if((tu.s(f,v.p[p],V)<0)!=(tu.s(f,v.p[q],V)<0)) e.push_back({p,q,2,f});
            }
            if(e.empty()) continue;
            if(e.size()!=2) refuse("tumble: contact line cuts a side face more than twice");
            add_patch(e[0],e[1],t0,t1,v.n[f],"face "+std::to_string(f));
        }
        // edges
        for(auto& [ij,f]:v.left) {
            auto [i,j]=ij;
            if(i>j) continue;
            int g2=v.left.at({j,i});
            double fi=tu.s(f,v.p[i],V),fj=tu.s(f,v.p[j],V),gi=tu.s(g2,v.p[i],V),gj=tu.s(g2,v.p[j],V);
            std::vector<std::pair<double,End>> c{{0.,{i,j,0,-1}},{1.,{i,j,1,-1}}};
            if((fi<0)!=(fj<0)) c.push_back({fi/(fi-fj),{i,j,2,f}});
            if((gi<0)!=(gj<0)) c.push_back({gi/(gi-gj),{i,j,2,g2}});
            std::stable_sort(c.begin(),c.end(),[](auto& x,auto& y){return x.first<y.first;});
            for(size_t k=0;k+1<c.size();++k) {
                double l=(c[k].first+c[k+1].first)/2;
                if(!(c[k+1].first-c[k].first>1e-12)) continue;
                double sf=fi+l*(fj-fi),sg=gi+l*(gj-gi);
                if(sf*sg<0) add_patch(c[k].second,c[k+1].second,t0,t1,v.n[f]+v.n[g2],"edge");
            }
        }
    }
    };
    // First the fold moments, then the patches with those moments as extra bounds.
    collect=true;
    all(bound);
    collect=false;
    if(!fold_moment.empty()) {
        bound.insert(bound.end(),fold_moment.begin(),fold_moment.end());
        std::stable_sort(bound.begin(),bound.end());
        std::vector<double> g2;
        for(double x:bound) if(g2.empty() || x-g2.back()>1e-9*(tb-ta)) g2.push_back(x);
        g2.back()=tb;
        bound=g2;
    }
    all(bound);
    // back in the start position, front in the end position
    for(int flank:{-1,1}) {
        double t0=flank<0?ta:tb;
        const auto at=T->m.at(t0);
        const Speed V=T->m.speed(t0);
        for(int f=0;f<int(v.face.size());++f) {
            auto& c=v.face[f];
            std::vector<V3> many;
            for(size_t i=0;i<c.size();++i) {
                int p=c[i],q=c[(i+1)%c.size()];
                auto side=[&](double l){V3 x=v.p[p]+l*(v.p[q]-v.p[p]);return flank*tu.s(f,x,V);};
                std::vector<double> l;
                if(side(0)>=0) l.push_back(0);
                int g2=v.left.at({q,p});
                for(int h:{f,g2}) {
                    double a=tu.s(h,v.p[p],V),b2=tu.s(h,v.p[q],V);
                    if((a<0)!=(b2<0)) {
                        double r=a/(a-b2);
                        if(r>0 && r<1 && side(r)>=-1e-14*S) l.push_back(r);
                    }
                }
                std::stable_sort(l.begin(),l.end());
                for(double r:l) {
                    V3 x=v.p[p]+r*(v.p[q]-v.p[p]);
                    if(many.empty() || norm(many.back()-x)>1e-12*S) many.push_back(x);
                }
            }
            if(many.size()>1 && norm(many.front()-many.back())<1e-12*S) many.pop_back();
            if(many.size()<3) continue;
            std::vector<V3> w;
            for(auto q:many) w.push_back(at.place(q));
            V3 nw=at.direction(v.n[f]);
            V3 X=unit(w[1]-w[0]);
            X=unit(X-dot(X,nw)*nw);
            V3 Y=cross(nw,X);
            double mx=1e300,my=1e300,Mx=-1e300,My=-1e300;
            for(auto q:w) {
                double x=dot(q-w[0],X),y=dot(q-w[0],Y);
                mx=std::min(mx,x);my=std::min(my,y);Mx=std::max(Mx,x);My=std::max(My,y);
            }
            double L=std::max(Mx-mx,My-my);
            if(!(L>1e-9*S)) continue;
            V3 O=w[0]+mx*X+my*Y;
            Candidate k;
            k.part=part;
            for(auto q:w) k.domain.push_back({dot(q-O,X)/L,dot(q-O,Y)/L});
            double area=0;
            for(size_t i=0;i<k.domain.size();++i) {
                auto a=k.domain[i],c2=k.domain[(i+1)%k.domain.size()];
                area+=a[0]*c2[1]-a[1]*c2[0];
            }
            if(!(area>1e-12)) continue;
            k.f=[O,X,Y,L](double u,double r){return O+(L*u)*X+(L*r)*Y;};
            k.d=flat();
            k.d.c=O;
            k.d.axis=nw;
            k.name=(flank<0?"begin ":"end ")+std::to_string(f);
            b.patches.push_back(std::move(k));
        }
    }
}
}

void polyhedron_tumble(Shell& shell,const Json& tool,const Json& bw) {
    Polyhedron v;
    if(is_kind(tool,"cuboid")) {
        auto d=read_box(tool);
        for(int i=0;i<8;++i) v.p.push_back(d.point(i&4?d.hi[0]:d.lo[0],i&2?d.hi[1]:d.lo[1],i&1?d.hi[2]:d.lo[2]));
        v.face={{0,1,3,2},{4,6,7,5},{0,4,5,1},{2,3,7,6},{0,2,6,4},{1,5,7,3}};
        // The order belongs to a right-handed frame of the box.
        if(dot(cross(d.e[0],d.e[1]),d.e[2])<0) for(auto& f:v.face) std::reverse(f.begin(),f.end());
    } else refuse("tumble: tool is not a convex polyhedron");
    auto T=read_tumble(std::move(v),bw);
    Bounding b;
    V3 lo,hi;
    b.scale=sweep_size(*T,lo,hi);
    const double S=b.scale;
    enveloping(T,b,0);
    b.choose=[T,S](V3 x,int) {
        double d=T->depth(x,-1e-6*S);
        if(d>-1e-9*S) return 1;
        if(d<-1e-6*S) return -1;
        return 0;
    };
    limit(shell,b);
}

namespace {
V2 plus2(V2 a,V2 b){return {a[0]+b[0],a[1]+b[1]};}
V2 min2(V2 a,V2 b){return {a[0]-b[0],a[1]-b[1]};}
V2 mul2(double s,V2 a){return {s*a[0],s*a[1]};}
double kr2(V2 a,V2 b){return a[0]*b[1]-a[1]*b[0];}
double in2(V2 a,V2 b){return a[0]*b[0]+a[1]*b[1];}
double length2(V2 a){return dmath::hypot(a[0],a[1]);}
// A truncated pyramid over a trapezoid, optionally rotated about an axis. The apex is O, the truncations are
// perpendicular to the direction towards P.
struct Stomp {
    Polyhedron v;
    bool read(const Json& tool) {
        const Json* j=&tool;
        V3 ap{},ar{0,0,1};
        double angle=0;
        if(is_kind(tool,"rotate")) {
            if(tool.size()!=4) return false;
            j=&tool[1];
            ap=tool[2][0].v3();
            if(!(norm(tool[2][1].v3())>0)) return false;
            ar=unit(tool[2][1].v3());
            angle=tool[3].num()*PI/180;
        }
        if(!is_kind(*j,"pyramid_frustum") || j->size()!=6 || !is_kind((*j)[4],"trapezoid")) return false;
        auto rotate=[&](V3 p){return ap+roll(p-ap,ar,angle);};
        auto aim=[&](V3 r){return roll(r,ar,angle);};
        V3 O=rotate((*j)[1].v3()),M=rotate((*j)[2].v3())-O;
        if(!(norm(M)>0) || !(norm((*j)[3].v3())>0)) return false;
        V3 axis=unit(M),V=unit(aim((*j)[3].v3()));
        V=unit(V-dot(V,axis)*axis);
        V3 U=cross(V,axis);
        auto& q=(*j)[4];
        double h=q[1].num(),b=q[2].num()/2,m=dmath::tan(q[3].num()*PI/180);
        double near=(*j)[5][0].num(),far=(*j)[5][1].num();
        if(!(h>0 && b>h*instr::abs(m) && near>0 && far>near)) refuse("truncated pyramid: invalid sizes");
        std::vector<V3> z;
        for(int i:{-1,1}) for(int l:{i,-i}) z.push_back(M+(i*h)*V+(l*(b-i*h*m))*U);
        for(auto& r:z) if(!(dot(axis,r)>0)) refuse("truncated pyramid: trapezoid not in front of the apex");
        for(auto& r:z) v.p.push_back(O+(near/dot(axis,r))*r);
        for(auto& r:z) v.p.push_back(O+(far/dot(axis,r))*r);
        v.face={{0,1,2,3},{4,5,6,7}};
        for(int k=0;k<4;++k) v.face.push_back({k,(k+1)%4,4+(k+1)%4,4+k});
        // orient outward
        V3 c{};
        for(auto& p:v.p) c=c+(1./8)*p;
        for(auto& f:v.face) {
            V3 n{};
            for(size_t i=0;i<f.size();++i) n=n+cross(v.p[f[i]]-c,v.p[f[(i+1)%f.size()]]-c);
            if(dot(n,v.p[f[0]]-c)<0) std::reverse(f.begin(),f.end());
        }
        return true;
    }
};

// Solid of revolution of a polygon (z, rho) about an axis.
struct Rev {
    V3 O,Z,X,Y;
    std::vector<V2> pr;  // (rho, z), counter-clockwise
    void read(const Json& w) {
        if(!is_kind(w,"revolved") || w.size()!=4) refuse("workpiece is not a solid of revolution");
        O=w[1].v3();
        if(!(norm(w[2].v3())>0)) refuse("solid of revolution: invalid axis");
        Z=unit(w[2].v3());
        V3 a=instr::abs(Z[0])<.9?V3{1,0,0}:V3{0,1,0};
        X=unit(a-dot(a,Z)*Z);
        Y=cross(Z,X);
        for(auto& q:w[3].a) {
            if(!(q[1].num()>0)) refuse("solid of revolution: profile touches the axis");
            pr.push_back({q[1].num(),q[0].num()});
        }
        if(pr.size()<3) refuse("solid of revolution: profile with fewer than three corners");
        double area=0;
        for(size_t i=0;i<pr.size();++i) area+=kr2(pr[i],pr[(i+1)%pr.size()]);
        if(!(instr::abs(area)>0)) refuse("solid of revolution: degenerate profile");
        if(area<0) std::reverse(pr.begin(),pr.end());
    }
    V3 point(double th,V2 q) const {const auto t=dmath::sincos(th);return O+(q[0]*t.c)*X+(q[0]*t.s)*Y+q[1]*Z;}
    // Signed distance in the meridian plane, negative inside.
    double distance(V3 x) const {
        V3 d=x-O;
        double z=dot(d,Z);
        V2 p{norm(d-z*Z),z};
        double best=1e300;
        bool in=false;
        for(size_t i=0,j=pr.size()-1;i<pr.size();j=i++) {
            V2 a=pr[j],b=pr[i],e=min2(b,a);
            double l=std::clamp(in2(min2(p,a),e)/in2(e,e),0.,1.);
            best=std::min(best,length2(min2(p,plus2(a,mul2(l,e)))));
            if(((a[1]>p[1])!=(b[1]>p[1])) && p[0]<(b[0]-a[0])*(p[1]-a[1])/(b[1]-a[1])+a[0]) in=!in;
        }
        return in?-best:best;
    }
    double size() const {
        double r=0,lo=1e300,hi=-1e300;
        for(auto q:pr) {r=std::max(r,q[0]);lo=std::min(lo,q[1]);hi=std::max(hi,q[1]);}
        return instr::sqrt(8*r*r+(hi-lo)*(hi-lo));
    }
    // Every profile side in pieces of an eighth of a turn.
    void patches(Bounding& b,int part) const {
        constexpr int N=8;
        for(size_t i=0;i<pr.size();++i) {
            V2 a=pr[i],c=pr[(i+1)%pr.size()];
            for(int k=0;k<N;++k) {
                double t0=2*PI*k/N,t1=2*PI*(k+1)/N;
                auto self=*this;
                Candidate kd;
                kd.part=part;
                kd.f=[self,a,c,t0,t1](double s,double r){return self.point(t0+s*(t1-t0),plus2(a,mul2(r,min2(c,a))));};
                kd.name="revolved "+std::to_string(i)+" "+std::to_string(k);
                b.patches.push_back(std::move(kd));
            }
        }
    }
};
}

// Two coupled rotations with skew axes: the closed form of the crossed route does not hold. Then the general envelope
// with bounding.
bool polyhedron_skew(const Json& o) {
    auto t=o.field("tool"),w=o.field("workpiece"),b=o.field("motion"),op=o.field("operation");
    if(!(t && w && b && op && op->s=="difference" && is_kind(*t,"rotate") && is_kind(*w,"revolved") &&
         is_kind(*b,"rotations") && (*b).size()==5 && (*t).size()==4 && is_kind((*t)[1],"pyramid_frustum")))
        return false;
    V3 O=(*t)[1][1].v3();
    V3 A=unit((*b)[3][1].v3()),B=unit((*b)[4][1].v3());
    return norm(cross((*b)[3][0].v3()-O,A))>1e-10 || norm(cross((*b)[4][0].v3()-O,B))>1e-10;
}

void polyhedron_operation(Shell& shell,const Json& o) {
    Stomp st;
    if(!st.read(*o.field("tool"))) refuse("tool is not a truncated pyramid");
    Rev w;
    w.read(*o.field("workpiece"));
    auto T=read_tumble(std::move(st.v),*o.field("motion"));
    Bounding b;
    V3 lo,hi;
    double sv=sweep_size(*T,lo,hi);
    b.scale=std::max(sv,w.size());
    const double S=b.scale;
    // The cell size follows the smallest piece of the tool.
    double small=1e300;
    for(auto& f:T->v.face) for(size_t i=0;i<f.size();++i)
        small=std::min(small,norm(T->v.p[f[i]]-T->v.p[f[(i+1)%f.size()]]));
    b.grid_cell=std::min(S/120,small/4);
    w.patches(b,0);
    enveloping(T,b,1);
    b.times[1]=true;
    b.choose=[T,w,S](V3 x,int part) {
        // Both distances are known up to rounding; thin regions between almost coinciding curves have small distances.
        if(part==0) {
            double d=T->depth(x,-1e-10*S);
            if(d>1e-10*S) return 1;
            if(d<-1e-10*S) return -1;
            return 0;
        }
        double dw=w.distance(x);
        if(dw>1e-10*S) return -1;
        double d=T->depth(x,-1e-10*S);
        if(d<-1e-10*S) return -1;
        if(dw<-1e-10*S) return 1;
        return 0;
    };
    b.margin=[T,w](V3 x,int part) {
        double d=T->depth(x);
        return part==0?-d:std::max(w.distance(x),-d);
    };
    limit(shell,b);
}
}
