// Ring that tumbles about two axes: envelope from offset surfaces and end rings, where it closes locally.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <memory>
#include "core/libm.h"

namespace wkern::body_sweep {
namespace {
V3 roll(V3 x,V3 axis,double h) {
    double c=dmath::cos(h);
    return c*x+dmath::sin(h)*cross(axis,x)+((1-c)*dot(x,axis))*axis;
}

// A ring about an axis parallel to the first rotation axis. The displacement of the center and the second rotation
// together determine the moving center circle. The two normals to its trace give n.v=0 on the tube.
struct Roll {
    V3 A,B,z,n,c,x,y;
    double R,r,v,w,a,b;
    V3 point(int flank,int side,double u,double q) const {
        double t=(flank>0?b:a)+flank*std::min(q,0.);
        auto h=roll(c-A,z,v*t);
        auto e=dmath::cos(u)*x+dmath::sin(u)*y;
        auto p=A+h+R*e-B;
        auto D=v*cross(z,h)+w*cross(n,p);
        double d=dot(D,e),l=dot(D,z),m=dmath::hypot(d,l);
        if(!(m>1e-6*R)) refuse("tumble: normal velocity of the center circle vanishes");
        double k=std::max(q,0.)*R/r;
        auto U=(1/m)*(l*e-d*z),V=(1/m)*(d*e+l*z);
        return B+roll(p+(side*r*dmath::cos(k))*U+(flank*r*dmath::sin(k))*V,n,w*t);
    }
    Surface cap(int flank) const {
        double t=flank>0?b:a;
        return torus(B+roll(A+roll(c-A,z,v*t)-B,n,w*t),roll(z,n,w*t),R,r);
    }
    double distance(V3 p,double t) const {
        auto q=roll(p-B,n,-w*t)+B-A-roll(c-A,z,v*t);
        double h=dot(z,q);
        return dmath::hypot(h,norm(q-h*z)-R)-r;
    }
};

// Two almost coinciding end rings. Along the intersection line the contact on both sides can lie on the lateral face
// (q<0) or on the cap (q>0). Take as free parameter a combination of the azimuth and the difference of the two arc
// parameters, also where the azimuth reverses.
struct Seam {
    Roll b;
    int side;
    double angle(double t,V3 q,int flank) const {
        return flank>0?t+side*dmath::cos(t)*(q[0]-q[1]):q[2];
    }
    V3 loose(double t) const {
        Roll local=b;
        local.A=b.A-b.B;
        local.c=b.c-b.B;
        local.B={};
        auto f=[&](V3 q) {
            return local.point(1,side,angle(t,q,1),q[0])-local.point(-1,side,q[2],q[1]);
        };
        V3 q{0,0,t};
        // Locally a circular arc cuts its tangent at a distance of order sqrt(2*r*shift). Start on the visible cap.
        double difference=dot(b.cap(1).c-b.cap(-1).c,roll(dmath::cos(t)*b.x+dmath::sin(t)*b.y,b.n,b.w*b.b));
        double cap=std::sqrt(2*b.r*std::abs(difference))/b.R;
        for(int i=0;i<64;++i) {
            if(i==32) {
                q=side*difference>0?V3{cap,-cap/2,t}:V3{-cap/2,cap,t};
                q[2]=angle(t,q,1);
            }
            auto h=f(q);
            V3 d[3];
            for(int j=0;j<3;++j) {
                V3 e{};
                double l=i<8?1e-7:1e-9;
                e[j]=l;
                d[j]=(.5/l)*(f(q+e)-f(q-e));
            }
            double a=dot(d[0],cross(d[1],d[2]));
            if(!(std::abs(a)>1e-10*b.R*b.R*b.R)) refuse("tumble: tangent contact on the closing seam");
            V3 delta=(1/a)*V3{dot(h,cross(d[1],d[2])),dot(h,cross(d[2],d[0])),dot(h,cross(d[0],d[1]))};
            if(norm(delta)<2e-11 && norm(h)<2e-11*b.R) return q-delta;
            double m=std::max({std::abs(delta[0]),std::abs(delta[1]),std::abs(delta[2])});
            double step=std::min(1.,.02/m);
            if(i>=50) while(step>1e-4 && norm(f(q-step*delta))>norm(h)) step*=.5;
            q=q-step*delta;
        }
        refuse("tumble: no single intersection branch between the end positions at "+std::to_string(t));
    }
};

double mix(double a,double b,double t) {return a+(b-a)*t;}

void close(Shell& s,Seam seam) {
    auto b=seam.b;
    int side=seam.side;
    std::vector<double> kn;
    constexpr int n=144;
    double t0=-PI/2;
    auto prior=seam.loose(t0);
    for(int i=1;i<=n;++i) {
        double t=t0+2*PI*i/n;
        auto q=seam.loose(t);
        if(std::max(std::abs(q[0]),std::abs(q[1]))>.5*b.r/b.R)
            refuse("tumble: end rings lie too far apart");
        for(int j:{0,1}) if((prior[j]<0)!=(q[j]<0)) {
            double l=t-2*PI/n,h=t;
            for(int k=0;k<38;++k) {
                double m=(l+h)/2;
                if((seam.loose(m)[j]<0)==(q[j]<0)) h=m; else l=m;
            }
            kn.push_back((l+h)/2);
        }
        prior=q;
    }
    if(kn.size()!=4) refuse("tumble: several alternations of cap and lateral face");
    std::stable_sort(kn.begin(),kn.end());
    int is_double=-1;
    for(int i=0;i<4;++i) {
        auto q=seam.loose((kn[i]+(i<3?kn[i+1]:kn[0]+2*PI))/2);
        if(q[0]>0 && q[1]>0) is_double=i;
    }
    if(is_double<0) refuse("tumble: no intersection of both end caps");
    auto bound=[&](int i) {
        int k=is_double+i;
        return kn[k%4]+(k/4)*2*PI;
    };
    // The short cap-cap intersection and the short lateral-lateral intersection are connected by two long mixed
    // intersection lines.
    auto cache=std::make_shared<std::map<double,V3>>();
    auto slice=[=](double t,int flank) {
        auto it=cache->try_emplace(t,V3{});
        if(it.second) it.first->second=seam.loose(t);
        auto q=it.first->second;
        return V2{seam.angle(t,q,flank),q[flank>0?0:1]};
    };
    double start=(bound(0)+bound(1))/2;
    double between[4]{start,start+PI-.15,start+PI+.15,start+2*PI};
    for(int flank:{-1,1}) {
        for(int j=1;j<=3;++j) {
            double l=bound(j),h=bound(j+1);
            bool cap=slice((l+h)/2,flank)[1]>0;
            if(cap && j==2) refuse("tumble: no common lateral arc");
            // Concentrate the parameter points at the transitions to double contact.
            auto seam_point=[=](double u) {
                double x=j==2?u:u*(.005+.995*u*(3-2*u));
                return slice(mix(l,h,x),flank);
            };
            bool left=j==1;
            double a=seam_point(0)[0],c=seam_point(1)[0];
            double d=bound(left?0:5);
            if(cap) {
                if(left) a=slice(d,flank)[0]; else c=slice(d,flank)[0];
            }
            auto edge=[=](double u) {
                if(cap) return V2{mix(a,c,u),0};
                auto q=seam_point(u);
                return V2{q[0],std::min(0.,q[1])};
            };
            double x=between[j-1],y=between[j];
            auto f=[=](double u,double v) {
                auto p=edge(u);
                return b.point(flank,side,mix(mix(x,y,u),p[0],v),mix(-(b.b-b.a)/2,p[1],v));
            };
            s.piece(f,{},flank*side<0);
            if(cap) {
                auto g=[=](double u,double v) {
                    auto p=seam_point(u);
                    double t=left?l:h;
                    auto q=slice(mix(d,t,v),flank);
                    auto e=slice(t,flank);
                    double m=left?1-u:u;
                    double angle=mix(mix(a,c,u),p[0],v)+m*(q[0]-mix(left?a:c,e[0],v));
                    return b.point(flank,side,angle,v*p[1]+m*(q[1]-v*e[1]));
                };
                s.piece(g,b.cap(flank),flank*side<0);
            }
        }
    }
}

// An open trace can get a crease at the end. A point of the inner wall touches the torus at t and also lies on the
// torus at t+h. Divide the implicit torus equation by the known double root h=0. The system then stays usable at the
// tip too, where h goes to zero. On a self-intersection value and derivative both vanish.
struct Fold {
    Roll b;
    int flank=1;
    V2 contact(V2 x,double h) const {
        double t=(flank>0?b.b:b.a)-flank*x[1];
        auto p=b.point(flank,-1,x[0],-x[1]);
        auto y=roll(p-b.B,b.n,-b.w*t),z=roll(b.c-b.A,b.z,b.v*t);
        constexpr int N=18;
        if(std::max(std::abs(b.w*h),std::abs(b.v*h))>.45)
            refuse("tumble: contact outside the local range of the end crease");
        V3 q[N]{};
        q[0]=y+b.B-b.A-z;
        for(int i=1;i<N;++i) {
            y=(-flank*b.w/i)*cross(b.n,y);
            z=(flank*b.v/i)*cross(b.z,z);
            q[i]=y-z;
        }
        double d[N]{},f[N]{},R2=b.R*b.R;
        for(int i=0;i<N;++i) {
            for(int j=0;j<=i;++j) d[i]+=dot(q[j],q[i-j]);
            f[i]=-4*R2*d[i];
            for(int j=0;j<=i;++j) f[i]+=4*R2*dot(q[j],b.z)*dot(q[i-j],b.z);
        }
        d[0]+=R2-b.r*b.r;
        double a=0,c=0;
        for(int i=N-1;i>=2;--i) {
            for(int j=0;j<=i;++j) f[i]+=d[j]*d[i-j];
            c=c*h+a;
            a=a*h+f[i];
        }
        return {a,c};
    }
    V2 is_double(V2 x,double h,bool end=false) const {
        auto f=[&](V2 y) {return contact(y,end?y[1]:h);};
        for(int i=0;i<24;++i) {
            auto a=f(x);
            V2 d[2];
            for(int j=0;j<2;++j) {
                V2 p=x;
                p[j]+=1.e-6;
                auto y=f(p);
                for(int k=0;k<2;++k) d[j][k]=1.e6*(y[k]-a[k]);
            }
            double m=d[0][0]*d[1][1]-d[0][1]*d[1][0];
            double u=(d[1][1]*a[0]-d[1][0]*a[1])/m,v=(d[0][0]*a[1]-d[0][1]*a[0])/m;
            x[0]-=u;x[1]-=v;
            if(dmath::hypot(u,v)<2.e-13) return x;
            if(!(x[1]>-1e-4 && x[1]<b.b-b.a)) break;
        }
        refuse("tumble: double contact of the end crease not simple");
    }
    V2 on_cap(V2 x) const {
        double t=flank>0?b.b:b.a;
        auto p=b.point(flank,-1,x[0],-x[1]);
        auto q=roll(p-b.B,b.n,-b.w*t)+b.B-b.A-roll(b.c-b.A,b.z,t*b.v);
        double u=dmath::atan2(dot(q,b.y),dot(q,b.x));
        u+=2*PI*std::round((x[0]-u)/(2*PI));
        double k=2*dmath::asin(norm(p-b.point(flank,-1,u,0))/(2*b.r));
        if(!(norm(p-b.point(flank,-1,u,k*b.r/b.R))<1e-10*b.R))
            refuse("tumble: intersection on the invisible half of the end cap");
        return {u,k};
    }
};

template<class F> double zero(F f,double l,double h) {
    bool sign=f(l)<0;
    if((f(h)<0)==sign) refuse("tumble: multiple intersection at the end crease");
    for(int i=0;i<46;++i) {
        double m=(l+h)/2;
        if((f(m)<0)==sign) l=m; else h=m;
    }
    return (l+h)/2;
}


V2 cut_fold(Shell& s,Roll b,V2 apex,V2 node,double l,double r,double H) {
    bool times=node[0]<apex[0];
    if(times) {
        b.y=-1*b.y;
        node[0]*=-1;
        apex[0]*=-1;
        r=-l;
    }
    Fold p{b};
    double h=node[1],left=p.on_cap(node)[0];
    double m=(left+r)/2,d=r-left;
    if(!(h>0 && d>0 && d<PI/2 && node[0]>apex[0] && apex[0]>left && h*3<b.b-b.a))
        refuse("tumble: several reversals in the intersection line of the end crease");
    // Between double contact and end cap only the torus equation remains. Intersect along rays to follow the turning
    // point in the azimuth.
    double angle=dmath::atan2(h,node[0]-m);
    auto cache=std::make_shared<std::map<double,V2>>();
    auto cap_line=[=](double u) {
        auto i=cache->try_emplace(u,V2{});
        if(i.second) {
            double a=angle*(1-u);
            auto point=[&](double t){return V2{m+t*dmath::cos(a),t*dmath::sin(a)};};
            double t=zero([&](double t){auto q=point(t);return p.contact(q,q[1])[0];},0,1.3*d);
            i.first->second=point(t);
        }
        return i.first->second;
    };
    double L=left-d,U=r+std::max(d,1.15*H);
    for(int j=0;j<3;++j) {
        auto arc=std::make_shared<std::map<double,V2>>();
        auto edge=[=](double u) {
            if(j==2) return cap_line(u);
            auto i=arc->try_emplace(u,V2{});
            if(i.second) {
                V2 x=j==0?V2{left,0}:apex,y=j==0?apex:node;
                i.first->second=p.is_double({mix(x[0],y[0],u),mix(x[1],y[1],u)},h*(j-1+u));
            }
            return i.first->second;
        };
        s.piece([=](double u,double v) {
            auto x=edge(u);
            double a=j==1?mix(L,U,u):j==0?L:U;
            double q=j==1?H:j==0?H*u:H*(1-u);
            return b.point(1,-1,mix(x[0],a,v),-mix(x[1],q,v));
        },{},times);
    }
    // On both sides of the cut-off piece the cap still has the full half section. The three pieces share one opposite
    // edge.
    for(int j=0;j<3;++j) s.piece([=](double u,double v) {
        auto q=j==1?p.on_cap(cap_line(u)):V2{j==0?mix(L,left,u):mix(r,U,u),0};
        double a=j==1?mix(L,U,u):j==0?L:U;
        return b.point(1,-1,mix(q[0],a,v),mix(q[1],PI,v)*b.r/b.R);
    },b.cap(1),!times);
    return times?V2{-U,-L}:V2{L,U};
}


// If the tube fills up the cavity in the middle, only a lens of the inner wall remains at each end. Its free edge runs
// in the opposite sense over the rest of the end ring.
std::vector<V2> arcs(Fold p,bool outer) {
    auto curvature=[&](double u){return p.contact({u,0},0)[0];};
    std::vector<double> roots;
    double step=2*PI/256;
    for(int i=0;i<256;++i) if((curvature(i*step)<0)!=(curvature((i+1)*step)<0))
        roots.push_back(zero(curvature,i*step,(i+1)*step));
    std::vector<V2> v;
    for(size_t i=0;i<roots.size();++i) {
        double l=roots[i],r=i+1<roots.size()?roots[i+1]:roots[0]+2*PI;
        if((curvature((l+r)/2)>0)==outer) v.push_back({l,r});
    }
    return v;
}

std::vector<double> lens(Shell& s,Roll b,int k,int n) {
    Fold p{b,k};
    std::vector<V2> visible;
    for(auto g:arcs(p,true)) {
        auto q=b.point(k,-1,(g[0]+g[1])/2,0);
        bool freeform=true;
        for(int i=0;i<=128;++i) if(b.distance(q,mix(b.a,b.b,i/128.))<-1e-8*b.r) freeform=false;
        if(freeform) visible.push_back(g);
    }
    if(visible.size()!=1) refuse("tumble: no single visible inner arc at the end");
    double l=visible[0][0],r=visible[0][1];
    auto cache=std::make_shared<std::map<double,V3>>();
    auto edge=[=](double u) {
        auto i=cache->try_emplace(u,V3{});
        if(i.second) {
            double a=mix(l,r,u);
            auto f=[&](double t) {
                if(t*std::max(std::abs(b.v),std::abs(b.w))<.2) return p.contact({a,t},t)[0];
                return b.distance(b.point(k,-1,a,-t),k>0?b.b:b.a);
            };
            double h=0;
            if(u>0 && u<1) {
                double d=(b.b-b.a)/64;
                for(int j=1;j<=64;++j) if(f(j*d)<0) {
                    h=zero(f,d*(j-1),d*j);
                    break;
                }
                if(h==0) refuse("tumble: the inner wall does not reach the end ring again");
            }
            auto q=p.on_cap({a,h});
            q[0]+=2*PI*std::round((mix(l,r-2*PI,u)-q[0])/(2*PI));
            i.first->second={h,q[0],q[1]};
        }
        return i.first->second;
    };
    double prior=l;
    for(int i=1;i<=128;++i) {
        auto v=edge(i/128.);
        if(!(v[1]<prior)) refuse("tumble: intersection of the inner wall reverses on the end cap");
        prior=v[1];
    }
    std::vector<double> angles;
    for(int j=0;j<n;++j) {
        auto x=[=](double u){return (j+u)/n;};
        angles.push_back(mix(l,r,x(0)));
        s.piece([=](double u,double v) {
            return b.point(k,-1,mix(l,r,x(u)),-v*edge(x(u))[0]);
        },{},k<0);
        s.piece([=](double u,double v) {
            return b.point(k,-1,mix(l,r,x(u)),v*PI*b.r/b.R);
        },b.cap(k),k>0);
        s.piece([=](double u,double v) {
            auto q=edge(x(u));
            return b.point(k,-1,q[1],mix(q[2],PI,v)*b.r/b.R);
        },b.cap(k),k<0);
    }
    for(int j=n;j>0;--j) angles.push_back(edge(double(j)/n)[1]+2*PI);
    return angles;
}

void lenses(Shell& s,Roll b) {
    constexpr int n=4;
    auto g=lens(s,b,-1,n),h=lens(s,b,1,n);
    // Link the division of both end rings with as little torsion as possible.
    auto difference=[&](double a) {return std::remainder(a-g[0],2*PI);};
    auto small=[&](double a,double c){return std::abs(difference(a))<std::abs(difference(c));};
    std::rotate(h.begin(),std::min_element(h.begin(),h.end(),small),h.end());
    g.push_back(g[0]+2*PI);
    h.push_back(h[0]);
    h[0]=g[0]+difference(h[0]);
    for(int j=0;j<2*n;++j) {
        h[j+1]+=2*PI*std::ceil((h[j]-h[j+1])/(2*PI));
        s.piece([=](double u,double v) {
            double a=mix(g[j],g[j+1],u),d=mix(h[j],h[j+1],u);
            return b.point(1,1,mix(a,d,v),(v-1)*(b.b-b.a));
        });
    }
}

void open_trace(Shell& s,Roll b) {
    V3 e=b.c-b.A;
    if(norm(cross(e,b.z))<1e-10*b.R) refuse("tumble: center on the first axis");
    b.y=unit(cross(b.z,e));
    b.x=cross(b.y,b.z);
    Fold p{b};
    auto folds=arcs(p,false);
    if(folds.empty()) {
        // Ordinary open tube without self-contact. The two half end rings connect the offset surfaces in the start and
        // end position.
        for(int i=0;i<2;++i) {
            for(int j:{1,-1}) {
                s.piece([=](double u,double v) {
                    return b.point(1,j,PI*(i+u),(v-1)*(b.b-b.a));
                },{},j<0);
                s.piece([=](double u,double v) {
                    return b.point(j,-1,PI*(i+u),v*PI*b.r/b.R);
                },b.cap(j),j>0);
            }
        }
        return;
    }
    if(!arcs({b,-1},false).empty()) return lenses(s,b);
    struct Cell {V2 apex,node;double l,r;};
    std::vector<Cell> v;
    double H=0;
    for(auto [l,r]:folds) {
        if(r-l>PI/2) refuse("tumble: self-contact outside the local end crease");
        auto apex=p.is_double({(l+r)/2,0},0);
        // Follow the branch from the tip until the last contact falls on the end position.
        auto node=apex;
        double h=0;
        for(int j=0;j<64 && node[1]>h;++j) {
            h+=.1*(r-l);
            node=p.is_double(node,h);
        }
        node=p.is_double(node,0,true);
        H=std::max({H,1.5*apex[1],1.7*node[1]});
        v.push_back({apex,node,l,r});
    }
    if(v.empty() || !(H<b.b-b.a)) refuse("tumble: end crease continues to the start position");
    std::vector<V2> slices;
    for(auto& q:v) slices.push_back(cut_fold(s,b,q.apex,q.node,q.l,q.r,H));
    auto strip=[&](double l,double r,bool plain) {
        auto rotate=[=](double u){return mix(l,r,u);};
        auto inner=[=](double u,double v) {return b.point(1,-1,rotate(u),-mix(H,b.b-b.a,v));};
        s.piece(inner);
        if(plain) {
            s.piece([=](double u,double v){return b.point(1,-1,rotate(u),-H*v);});
            s.piece([=](double u,double v){return b.point(1,-1,rotate(u),PI*v*b.r/b.R);},b.cap(1),true);
        }
        s.piece([=](double u,double v){return b.point(-1,-1,rotate(u),PI*v*b.r/b.R);},b.cap(-1));
        s.piece([=](double u,double v){return b.point(1,1,rotate(u),-(b.b-b.a)*v);},{},true);
    };
    for(size_t i=0;i<slices.size();++i) {
        double l=slices[i][1],r=i+1<slices.size()?slices[i+1][0]:slices[0][0]+2*PI;
        if(!(r>l)) refuse("tumble: overlapping creases in the end ring");
        strip(slices[i][0],l,false);
        int n=int(std::ceil((r-l)/PI));
        for(int j=0;j<n;++j) strip(mix(l,r,double(j)/n),mix(l,r,double(j+1)/n),true);
    }
}
}

// Whether tumble() can close the envelope locally: no singular contact line and, for a full second rotation, a closing
// seam close together. Otherwise the ring goes to the general bounding (ring_tumble).
bool tumble_local(const Json& tool,const Json& m) {
    if(!is_kind(tool,"torus") || m.size()!=5) return true;
    auto ring=read_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) return true;
    Roll b{m[3][0].v3(),m[4][0].v3(),unit(m[3][1].v3()),unit(m[4][1].v3()),ring.c,{},{},
          ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(!(std::abs(b.v)*(b.b-b.a)<4*PI && std::abs(b.w)*(b.b-b.a)<=2*PI+1e-12)) return true;
    if(norm(cross(ring.axis,b.z))>1e-12 || !(b.a<b.b)) return true;
    for(int sign:{1,-1}) {
        auto speed=[&](double t) {
            auto h=roll(b.c-b.A,b.z,b.v*t);
            auto d=b.v*cross(b.z,h)+b.w*cross(b.n,b.A+h-b.B);
            auto q=cross(b.z,d);
            if(norm(q)<1e-12*b.R) return 0.;
            auto e=sign*unit(q);
            return dot(b.z,d+b.w*b.R*cross(b.n,e));
        };
        double prior=speed(b.a);
        for(int i=1;i<=128;++i) {
            double t_now=speed(mix(b.a,b.b,i/128.));
            if(prior*t_now<=0) return false;
            prior=t_now;
        }
    }
    if(std::abs(std::abs(b.w)*(b.b-b.a)-2*PI)>1e-12) return true;
    auto p=roll(b.c-b.A,b.z,b.a*b.v)-roll(b.c-b.A,b.z,b.b*b.v);
    return norm(p)<.1*b.r && norm(p)>1e-6*b.r;
}

void tumble(Shell& s,const Json& tool,const Json& m) {
    if(!is_kind(tool,"torus") || m.size()!=5) refuse("tumble requires a ring and two axes");
    auto ring=read_torus(tool);
    if(norm(m[3][1].v3())==0 || norm(m[4][1].v3())==0) refuse("tumble: invalid axis");
    Roll b{m[3][0].v3(),m[4][0].v3(),unit(m[3][1].v3()),unit(m[4][1].v3()),ring.c,{},{},
          ring.R,ring.r,m[3][2].num(),m[4][2].num(),m[1].num()*PI/180,m[2].num()*PI/180};
    if(!(std::abs(b.v)*(b.b-b.a)<4*PI && std::abs(b.w)*(b.b-b.a)<=2*PI+1e-12))
        refuse("tumble: multiple turns");
    if(norm(cross(ring.axis,b.z))>1e-12 || !(b.a<b.b)) refuse("tumble: first axis not parallel to the ring axis");
    // D.e of the center circle is the projection of the velocity of its center onto the ray e. For both perpendicular
    // rays the second component D.z may not become zero at the same time.
    for(int sign:{1,-1}) {
        auto speed=[&](double t) {
            auto h=roll(b.c-b.A,b.z,b.v*t);
            auto d=b.v*cross(b.z,h)+b.w*cross(b.n,b.A+h-b.B);
            auto q=cross(b.z,d);
            if(norm(q)<1e-12*b.R) refuse("tumble: center moves along the ring axis");
            auto e=sign*unit(q);
            return dot(b.z,d+b.w*b.R*cross(b.n,e));
        };
        double prior=speed(b.a);
        for(int i=1;i<=128;++i) {
            double t_now=speed(mix(b.a,b.b,i/128.));
            if(prior*t_now<=0) refuse("tumble: normal velocity of the center circle vanishes, singular contact line");
            prior=t_now;
        }
    }
    if(std::abs(std::abs(b.w)*(b.b-b.a)-2*PI)>1e-12) {
        open_trace(s,b);
    } else {
        auto p=roll(b.c-b.A,b.z,b.a*b.v)-roll(b.c-b.A,b.z,b.b*b.v);
        if(!(norm(p)<.1*b.r && norm(p)>1e-6*b.r))
            refuse("tumble: no local closing seam between both end rings");
        b.y=unit(p);
        b.x=cross(b.y,b.z);
        for(int flank:{1,-1}) {
            s.part=flank==1?0:-1;
            close(s,{b,flank});
        }
    }
    // Search for position minima between grid points too. A jump to another contact branch can lie far from the
    // computed intersection line.
    for(const auto& piece:s.faces) {
        for(int i=0;i<=24;++i) for(int j=0;j<=16;++j) {
            V3 q=piece.f(i/24.,j/16.);
            auto distance=[&](double t) {
                double d=b.distance(q,t);
                if(!(d>=-1e-8*b.r))
                    refuse("tumble: envelope cuts another position of the tool");
                return d;
            };
            double step=(b.b-b.a)/128;
            double prior=distance(b.a),middle=distance(b.a+step);
            for(int k=2;k<=128;++k) {
                double t=b.a+k*step,t_now=distance(t);
                if(middle<prior && middle<=t_now) {
                    double l=t-2*step,h=t;
                    for(int n=0;n<26;++n) {
                        double u=(2*l+h)/3,v=(l+2*h)/3;
                        if(distance(u)<distance(v)) h=v; else l=u;
                    }
                }
                prior=middle;
                middle=t_now;
            }
        }
    }
}
}
