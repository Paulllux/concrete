// Bores through a block in the free route: holes, caps, laterals, volume and mesh.
#include "solids/bores.h"
#include "solids/boxes.h"
#include "solids/free.h"
#include "solids/radical.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
namespace i=algebra::volume;
using Z=BigInt;
using Q=algebra::Fraction;
using X=algebra::Real;
using Poly=algebra::Poly;
using M=std::array<double,3>;
using G=i::Bounds;

Coord size(const Z& v) {
    auto s=v.text();
    Coord m;
    if (std::from_chars(s.data(),s.data()+s.size(),m).ec!=std::errc{})
        throw Unsupported("scale of cone too large");
    return m;
}
Q kw(Q a) { return a*a; }
struct Hole {
    int z;
    Q x[2],y[2],r[2],h[2];
    Q a,b,c; // inverse of the quadratic form in the two transverse coordinates
    Q top,dx,dy,top_distance;
    bool sphere=false;
    Z from,until;
    Q left[2],right[2];
    Operation bbox,shape;
    algebra::Surface lateral;
    bool cut,plus;
};

// Project along the ruling onto both planes. The support point with outward normal n lies at C + r M n /
// sqrt(n' M n).
std::optional<Hole> free_hole(Operation d,Operation v,int z,bool cut,bool plus) {
    int x=(z+1)%3,y=(z+2)%3;
    auto u=v.direction;
    if (v.shape==Shape::sphere) {
        Hole g{};
        g.z=z; g.sphere=true; g.bbox=d; g.a=g.c=1;
        g.lateral=algebra::sphere(v.corner,v.radius);
        for (int j:{x,y})
            if (compare(Z(v.corner[j])-v.radius,d.corner[j])<=0 ||
                compare(Z(v.corner[j])+v.radius,Z(d.corner[j])+d.sizes[j])>=0) return {};
        Z l=Z(d.corner[z])-v.corner[z],h=l+d.sizes[z];
        if (compare(l,v.radius)>=0 || compare(h,-Z(v.radius))<=0) return {};
        g.from=compare(l,-Z(v.radius))<0 ? -Z(v.radius):l;
        g.until=compare(h,v.radius)>0 ? Z(v.radius):h;
        bool open=false;
        for (int k=0;k<2;++k) {
            g.x[k]=v.corner[x]; g.y[k]=v.corner[y]; g.h[k]=Z(d.corner[z])+Z(k)*d.sizes[z];
            auto t=k?h:l;
            if (compare(absolute(t),v.radius)<0) { g.r[k]=1; open=true; }
        }
        if (!open || cut) return {};
        return g;
    }
    if (!u[z]) return {};
    Z N=Z(u[x])*u[x]+Z(u[y])*u[y]+Z(u[z])*u[z];
    const bool cone=v.shape==Shape::cone;
    const bool slanted=cone && (u[x] || u[y]);
    Q slope,det,ellipse;
    const Z W=N-Z(u[z])*u[z];
    Z L;
    Hole g{};
    g.cut=cut; g.z=z; g.plus=plus; g.shape=v;
    if (cone) {
        if (v.radius==v.end_radius) return {};
        Q t(Z(v.radius)*v.length,Z(v.radius)-v.end_radius);
        auto top=v.corner;
        slope=Q(Z(v.end_radius)-v.radius,v.length);
        if (slanted) {
            L=N.root_floor();
            if (v.radius && compare(L*L,N)) return {};
            g.top_distance=t;
            g.top=t*u[z]/L;
            g.dx=t*u[x]/L; g.dy=t*u[y]/L;
            ellipse=1+kw(slope);
            det=Q(Z(u[z])*u[z])-kw(slope)*W;
            if (det.sign()<=0) return {};
        } else {
            g.top=Q(top[z])+t*(u[z]<0?-1:1);
            top[z]=0;
        }
        g.lateral=algebra::cone(top,u,kw(slope));
    } else g.lateral=algebra::cylinder(v.corner,u,v.radius);
    g.bbox=d;
    const Q tx(u[x],u[z]),ty(u[y],u[z]);
    g.a=1+kw(tx); g.b=tx*ty; g.c=1+kw(ty);
    if (slanted) {
        // With e = u/|u|, slope k and q=(ex,ey) the quadratic form in the section is I-(1+k²) q q'. Its
        // determinant is det/N. Include N/det in the inverse, so that the remaining factor |r0 ez+k dz| is
        // rational and stays linear between the caps.
        Q f=Q(N)/det;
        g.a=f*(1+ellipse*u[x]*u[x]/det);
        g.b=f*ellipse*u[x]*u[y]/det;
        g.c=f*(1+ellipse*u[y]*u[y]/det);
    }
    for (int k=0;k<2;++k) {
        g.h[k]=Z(d.corner[z])+Z(k)*d.sizes[z];
        Q dz=g.h[k]-v.corner[z];
        g.x[k]=Q(v.corner[x])+dz*tx; g.y[k]=Q(v.corner[y])+dz*ty;
        g.r[k]=v.radius;
        if (slanted) {
            Q rad=Q(Z(v.radius)*u[z],L)+slope*dz;
            g.r[k]=u[z]>0 ? rad : -rad;
            if (g.r[k].sign()<=0) return {};
            Q translation=(ellipse*u[z]*dz+slope*v.radius*L)/det;
            g.x[k]=Q(v.corner[x])+translation*u[x];
            g.y[k]=Q(v.corner[y])+translation*u[y];
            // Range of the projection on the axis over the full elliptical disk. The part in between then also
            // lies between the end planes of the cone, because all support functions are affine in dz on this
            // one nappe.
            auto middle=(Radical::root(N)*(dz*u[z])+slope*v.radius*W)/det;
            auto range=Radical::root(kw(rad)*W*N)/det;
            if ((middle-range).sign()<=0 || compare(middle+range,v.length)>=0) return {};
        } else if (cone) {
            Q t=dz*(u[z]<0?-1:1)/v.length;
            if (t.sign()<0 || compare(t,1)>0) return {};
            if (plus && (!t.sign() || !compare(t,1))) return {};
            g.r[k]=g.r[k]+t*(Z(v.end_radius)-v.radius);
            if (g.r[k].sign()<=0) return {};
        } else {
            // Height along the cylinder axis is dz*|u|/uz with extent r*sqrt(ux²+uy²)/|uz|. Square only after a
            // sign check.
            Q p=dz*(u[z]<0?-1:1);
            Q t=kw(g.r[k])*(N-Z(u[z])*u[z]);
            if (p.sign()<0 || compare(kw(p)*N,t)<0) return {};
            Q h=Q(v.length)*absolute(Z(u[z]));
            Q over=kw(h)-kw(p)*N-t;
            if (over.sign()<0 || compare(kw(over),4*kw(p)*N*t)<0) return {};
            if (plus && (!compare(kw(p)*N,t) || !compare(kw(over),4*kw(p)*N*t))) return {};
        }
        auto past=[&](int j,Q m,Q w) {
            Q l=m-d.corner[j],r=Q(d.sizes[j])-l;
            return l.sign()>0 && r.sign()>0 && compare(kw(l),w)>0 && compare(kw(r),w)>0;
        };
        if (!past(x,g.x[k],kw(g.r[k])*g.a) || !past(y,g.y[k],kw(g.r[k])*g.c)) return {};
    }
    return g;
}

algebra::Point support(const Hole& g,int k,int j,bool local=false) {
    int z=g.z,x=(z+1)%3,y=(z+2)%3;
    Q w=j%2 ? g.c:g.a,t=g.r[k]*(j<2?1:-1)/w;
    std::array<Q,3> c{},m{};
    if (g.sphere) w=kw(g.lateral.r)-kw(g.h[k]-g.lateral.p[z]);
    c[x]=local ? g.x[k]-g.dx : g.x[k];
    c[y]=local ? g.y[k]-g.dy : g.y[k];
    c[z]=local ? g.h[k]-g.top:g.h[k];
    m[x]=t*(j%2 ? g.b:g.a); m[y]=t*(j%2 ? g.c:g.b);
    std::array<Poly,3> p;
    Z d=1;
    for (int i=0;i<3;++i) d=d*c[i].n*m[i].n;
    for (int i=0;i<3;++i) p[i]=Poly(c[i].t*(d/c[i].n))+Poly::x()*(m[i].t*(d/m[i].n));
    return algebra::Point(square_root(X(w)),std::move(p),Poly(d));
}
void ring(BRep& b,const Hole& g,int k,Id cap,Id lateral) {
    auto& geo=*b.freeform;
    Id p=Id(geo.knots.size()),h=Id(b.half_edges.size());
    Curve c{-1};
    c.definition=Id(geo.curves.size());
    auto face=geo.surfaces[b.faces[cap].surface.definition];
    if (g.top.sign()) {
        auto h1=g.h[k]-g.top;
        Point normal{}; normal[g.z]=size(h1.n);
        face=algebra::face(normal,h1.t);
    }
    geo.curves.emplace_back(g.lateral,face);
    const bool positive=g.cut==bool(k);
    auto loop=[&](Id f,Id j) {
        auto l=Id(b.loops.size());
        b.faces[f].loops.push_back(l);
        b.loops.push_back({j,f});
        return l;
    };
    Id l=loop(positive?cap:lateral,h),r=loop(positive?lateral:cap,h+1);
    for (Id j=0;j<4;++j) {
        geo.knots.push_back(support(g,k,j));
        if (g.top.sign())
            geo.caps.at(b.faces[lateral].surface.definition).local.emplace(p+j,support(g,k,j,true));
        Id a=p+j,e=p+(j+1)%4,i=Id(b.edges.size());
        b.edges.push_back({a,e,h+2*j,h+2*j+1,c});
        b.half_edges.push_back({a,h+2*((j+1)%4),h+2*j+1,l,i});
        b.half_edges.push_back({e,h+2*((j+3)%4)+1,h+2*j,r,i});
    }
}
// Follow the same ruling from the ellipse to the end circle. The projection on the axis uses raw = u.(P-P0).
// Multiplying numerator and denominator by |u| keeps the divisor, also for a cone with apex, a rational
// expression with at most one square root.
void head(BRep& b,const Hole& g,int k,Id wall) {
    using R=Radical;
    using V=std::array<R,3>;
    auto& geo=*b.freeform;
    const auto& v=g.shape;
    auto u=v.direction;
    int z=g.z,x=(z+1)%3,y=(z+2)%3;
    int ending=k^(u[z]<0);
    Coord height=ending ? v.length : 0;
    Coord r1=v.shape==Shape::cyl ? v.radius : v.end_radius;
    Coord radius=ending ? r1 : v.radius;
    if (!radius) return; // an apex has no planar end disk
    Z N,d;
    for (int j=0;j<3;++j) {
        N+=Z(u[j])*u[j];
        d+=Z(u[j])*v.corner[j];
    }
    R length=R::root(N);
    Q slope(Z(r1)-v.radius,v.length);
    Id cap=Id(b.faces.size()),p=Id(geo.knots.size()),h=Id(b.half_edges.size());
    Surface face{-1,0}; face.definition=Id(geo.surfaces.size());
    geo.surfaces.push_back(algebra::face(u,d));
    if (height) geo.caps.emplace(face.definition,EndCap{u,height,{},{}});
    b.faces.push_back({face,ending?1:-1,0,{}});
    b.shells[0].faces.push_back(cap);
    Curve c{-1}; c.definition=Id(geo.curves.size());
    // In the shifted-back cap chart the cut circle is also the section with the coaxial cylinder of the end
    // radius concerned.
    geo.curves.emplace_back(algebra::cylinder(v.corner,u,radius),geo.surfaces.back());
    auto loop=[&](Id f,Id j) {
        auto l=Id(b.loops.size());
        b.faces[f].loops.push_back(l);
        b.loops.push_back({j,f});
        return l;
    };
    Id l=loop(k?cap:wall,h),r=loop(k?wall:cap,h+1);
    auto lateral_id=b.faces[wall].surface.definition;
    for (Id j=0;j<4;++j) {
        auto w=j%2 ? g.c : g.a;
        R factor=R::root(w)*(g.r[k]*(j<2?1:-1)/w);
        V q{};
        q[x]=factor*(j%2 ? g.b : g.a)+(g.x[k]-v.corner[x]);
        q[y]=factor*(j%2 ? g.c : g.b)+(g.y[k]-v.corner[y]);
        q[z]=g.h[k]-v.corner[z];
        auto raw=q[0]*u[0]+q[1]*u[1]+q[2]*u[2];
        auto scale=length*radius/(length*v.radius+raw*slope);
        V local{},point{};
        for (int i=0;i<3;++i) {
            local[i]=(q[i]-raw*u[i]/N)*scale+v.corner[i];
            point[i]=local[i]+R(height)*u[i]/length;
        }
        geo.knots.push_back(radical_point(point,{},R(0)));
        if (height) geo.caps.at(face.definition).local.emplace(p+j,radical_point(local,{},R(0)));
        if (g.top.sign()) {
            point[x]=point[x]-g.dx; point[y]=point[y]-g.dy; point[z]=point[z]-g.top;
            geo.caps.at(lateral_id).local.emplace(p+j,radical_point(point,{},R(0)));
        }
        Id a=p+j,e=p+(j+1)%4,i=Id(b.edges.size());
        b.edges.push_back({a,e,h+2*j,h+2*j+1,c});
        b.half_edges.push_back({a,h+2*((j+1)%4),h+2*j+1,l,i});
        b.half_edges.push_back({e,h+2*((j+3)%4)+1,h+2*j,r,i});
    }
}

G volume_hole(const Hole& g,std::size_t bits) {
    if (g.sphere) return i::sphere_zone(g.lateral.r,g.from,g.until,bits);
    const auto& d=g.bbox;
    const Q r=g.r[0],s=g.r[1];
    Q factor=(kw(r)+r*s+kw(s))*d.sizes[g.z]/3;
    auto h=square_root(X(g.a*g.c-kw(g.b)));
    auto p=i::cylinder(1,1,bits);
    auto w=i::bounds(h,bits);
    G v{p.low*w.low*factor.t,p.high*w.high*factor.t,p.denominator*w.denominator*factor.n};
    if (g.plus) {
        const auto& a=g.shape;
        auto r1=a.shape==Shape::cyl ? a.radius : a.end_radius;
        return v-i::cone(a.radius,r1,a.length,bits);
    }
    return v;
}

// A separating plane for the mesh must be completely free. The extrema of an affine support function lie on the
// two end faces. For this sufficient condition round the width outward on the input grid.
void range(Hole& g) {
    for (int j=0;j<2;++j) {
        auto& m=j?g.y:g.x;
        for (int k=0;k<2;++k) {
            auto w=g.sphere ? kw(g.lateral.r):kw(g.r[k])*(j?g.c:g.a);
            auto t=(w.t/w.n).root_floor();
            if (compare(t*t*w.n,w.t)<0) t+=1;
            if (!k || compare(g.left[j],m[k]-t)>0) g.left[j]=m[k]-t;
            if (!k || compare(g.right[j],m[k]+t)<0) g.right[j]=m[k]+t;
        }
    }
}

Mesh mesh_holes(const std::vector<Hole>& holes,int axis) {
    constexpr Id m=128;
    Mesh n;
    auto append=[&](int z,double u,double v,double h) {
        Id i=Id(n.samples.size());
        auto& p=n.samples.emplace_back();
        p[(z+1)%3]=u; p[(z+2)%3]=v; p[z]=h;
        return i;
    };
    auto three=[&](Id i,Id j,Id k,bool around) {
        if (around) std::swap(i,j);
        n.triangles.push_back({i,j,k});
    };
    auto bridge=[&](Id i,Id j,Id k,Id l,bool around) { three(i,j,k,around); three(i,k,l,around); };
    auto connect=[&](Id a,Id b,bool around) {
        for (Id j=0;j<m;++j) {
            auto t=(j+1)%m;
            bridge(a+j,a+t,b+t,b+j,around);
        }
    };
    const double pi=pi_d;
    Id previous[2][4]{};
    for (std::size_t cell=0;cell<holes.size();++cell) {
        auto& g=holes[cell];
        const auto& d=g.bbox;
        int z=g.z,x=(z+1)%3,y=(z+2)%3;
        const double a=g.a.value(),b=g.b.value(),c=g.c.value();
        Id angle[2][4]{},ring_id[2]{none,none};
        double low[2]={double(d.corner[x]),double(d.corner[y])};
        double high[2]={low[0]+double(d.sizes[x]),low[1]+double(d.sizes[y])};
        if (cell) low[axis]=((holes[cell-1].right[axis]+g.left[axis])/2).value();
        if (cell+1<holes.size()) high[axis]=((g.right[axis]+holes[cell+1].left[axis])/2).value();
        auto perimeter=[&](double u,double v,double r,double h) {
            Id start=Id(n.samples.size());
            for (Id j=0;j<m;++j) {
                auto t=2*pi*j/m;
                auto l=dmath::cos(t),s=dmath::sin(t),du=a*l+b*s,dv=b*l+c*s;
                auto w=r/std::sqrt(l*du+s*dv);
                append(z,u+w*du,v+w*dv,h);
            }
            return start;
        };
        for (int k=0;k<2;++k) {
            const double u=g.x[k].value(),v=g.y[k].value(),h=g.h[k].value();
            if (g.r[k].sign()) {
                double r=g.sphere ? std::sqrt((kw(g.lateral.r)-kw(g.h[k]-g.lateral.p[z])).value()):g.r[k].value();
                ring_id[k]=perimeter(u,v,r,h);
            }
            Id i=ring_id[k];
            if (g.cut) {
                auto p=append(z,u,v,h);
                for (Id j=0;j<m;++j) three(p,i+j,i+(j+1)%m,!k);
                continue;
            }
            for (Id j=0;j<4;++j) {
                const bool px=j==0 || j==3,py=j<2;
                if (cell && !(axis?py:px)) angle[k][j]=previous[k][j^(axis?3:1)];
                else angle[k][j]=append(z,px?high[0]:low[0],py?high[1]:low[1],h);
            }
            if (i==none) {
                bridge(angle[k][0],angle[k][1],angle[k][2],angle[k][3],!k);
                continue;
            }
            for (Id j=0;j<4;++j) {
                auto p=angle[k][j];
                three(angle[k][(j+3)%4],p,i+j*m/4,!k);
                for (Id t=j*m/4;t<(j+1)*m/4;++t) three(p,i+(t+1)%m,i+t,!k);
            }
        }
        if (g.plus) {
            const auto& v=g.shape;
            auto u=v.direction;
            double l=dmath::hypot(double(u[0]),double(u[1]),double(u[2]));
            M direction{double(u[0])/l,double(u[1])/l,double(u[2])/l};
            Coord r1=v.shape==Shape::cyl ? v.radius : v.end_radius;
            for (int k:{0,1}) {
                bool ending=bool(k)!=(u[z]<0);
                double r=double(ending ? r1 : v.radius);
                auto middle=Id(n.samples.size());
                M p;
                for (int j=0;j<3;++j) p[j]=double(v.corner[j])+direction[j]*(ending ? double(v.length) : 0.);
                n.samples.push_back(p);
                Id perimeterId=ring_id[k];
                if (r>0) {
                    perimeterId=Id(n.samples.size());
                    for (Id j=0;j<m;++j) {
                        M q=n.samples[ring_id[k]+j];
                        double along=0;
                        for (int i=0;i<3;++i) {
                            q[i]-=double(v.corner[i]);
                            along+=q[i]*direction[i];
                        }
                        for (int i=0;i<3;++i) q[i]-=along*direction[i];
                        double s=r/dmath::hypot(q[0],q[1],q[2]);
                        for (int i=0;i<3;++i) q[i]=p[i]+s*q[i];
                        n.samples.push_back(q);
                    }
                    connect(perimeterId,ring_id[k],k!=0);
                }
                for (Id j=0;j<m;++j) three(middle,perimeterId+j,perimeterId+(j+1)%m,!k);
            }
        } else if (!g.sphere) connect(ring_id[0],ring_id[1],!g.cut);
        else {
            auto u=g.x[0].value(),v=g.y[0].value(),R=double(g.lateral.r),cz=double(g.lateral.p[z]);
            auto angle_of=[&](Z t) { return dmath::atan2(t.approximation(),std::sqrt((Z(g.lateral.r)*g.lateral.r-t*t).approximation())); };
            const auto l=angle_of(g.from),h=angle_of(g.until);
            Id a0=ring_id[0];
            for (Id j=1;j<=m/2;++j) {
                double w=l+(h-l)*j/(m/2);
                Id a1=j==m/2 ? ring_id[1]:perimeter(u,v,R*dmath::cos(w),cz+R*dmath::sin(w));
                if (a0==none || a1==none) {
                    auto p=append(z,u,v,cz+(a0==none?-R:R));
                    Id t=a0==none ? a1:a0;
                    for (Id k=0;k<m;++k) three(p,t+k,t+(k+1)%m,a1==none);
                } else connect(a0,a1,true);
                a0=a1;
            }
        }
        if (!g.cut) for (Id j=0;j<4;++j) {
            auto t=(j+1)%4;
            if (!(cell && j==Id(axis+1)) && !(cell+1<holes.size() && j==Id((axis+3)%4)))
                bridge(angle[0][j],angle[0][t],angle[1][t],angle[1][j],false);
            for (int k=0;k<2;++k) previous[k][j]=angle[k][j];
        }
    }
    return n;
}
}

std::optional<BRep> bore(const std::vector<Operation>& ops) {
    if (ops.size()<2) return {};
    bool cut=ops[1].kind==OpKind::cut,plus=ops[1].kind==OpKind::plus;
    if ((cut || plus) && ops.size()!=2) return {};
    int k=(cut || plus) && ops[1].shape==Shape::box ? 1:0;
    auto& d=ops[k];
    if (d.shape!=Shape::box || d.radius) return {};
    for (std::size_t j=1;j<ops.size();++j) {
        auto& v=ops[j-k];
        if ((v.shape!=Shape::cyl && v.shape!=Shape::cone && !(ops.size()>2 && v.shape==Shape::sphere)) ||
            (!cut && !plus && v.kind!=OpKind::min)) return {};
    }
    for (int z=0;z<3;++z) {
        std::vector<Hole> holes;
        for (std::size_t j=1;j<ops.size();++j) {
            auto g=free_hole(d,ops[j-k],z,cut,plus);
            if (!g) break;
            if (ops.size()>2) range(*g);
            holes.push_back(std::move(*g));
        }
        if (holes.size()!=ops.size()-1) continue;
        int axis=0;
        if (holes.size()>1) for (;axis<2;++axis) {
            std::stable_sort(holes.begin(),holes.end(),[&](auto& l,auto& r){ return compare(l.left[axis],r.left[axis])<0; });
            bool freeform=true;
            for (std::size_t j=1;j<holes.size();++j)
                if (compare(holes[j-1].right[axis],holes[j].left[axis])>=0) freeform=false;
            if (freeform) break;
        }
        if (axis==2) continue;
        BRep b;
        Id cap[2]{none,none};
        if (cut) {
            b.freeform=std::make_shared<Geometry>();
            b.shells.emplace_back();
            Point u{}; u[z]=1;
            for (Id j=0;j<2;++j) {
                cap[j]=j;
                b.freeform->surfaces.push_back(algebra::face(u,holes[0].h[j].t));
                Surface a{-1,0}; a.definition=j;
                b.faces.push_back({a,j?1:-1,0,{}});
                b.shells[0].faces.push_back(j);
            }
        } else {
            auto block=d;
            block.kind=OpKind::base;
            auto bbox=boxes({block});
            if (!bbox) return {};
            b=std::move(*bbox);
            for (Id j=0;j<b.faces.size();++j) {
                auto& f=b.faces[j];
                if (b.freeform->surfaces[f.surface.definition].axis[z]) cap[f.sense>0]=j;
            }
        }
        for (auto& g:holes) {
            Surface m{-1,0}; m.definition=Id(b.freeform->surfaces.size());
            b.freeform->surfaces.push_back(g.lateral);
            if (g.top.sign()) {
                Point u{}; u[z]=1;
                if (g.top_distance.sign())
                    b.freeform->caps.emplace(m.definition,EndCap{g.lateral.axis,0,{},g.top_distance});
                else b.freeform->caps.emplace(m.definition,EndCap{u,0,{},g.top});
            }
            Id wall=none;
            for (int j=0;j<2;++j) if (g.r[j].sign()) {
                if (wall==none || plus) {
                    wall=Id(b.faces.size());
                    b.faces.push_back({m,(cut || plus)?1:-1,0,{}});
                    b.shells[0].faces.push_back(wall);
                }
                ring(b,g,j,cap[j],wall);
                if (plus) head(b,g,j,wall);
            }
        }
        auto row=std::make_shared<const std::vector<Hole>>(std::move(holes));
        b.freeform->compute=[row,cut,volume=Z(d.sizes[0])*d.sizes[1]*d.sizes[2]](std::size_t p) {
            G v;
            for (auto& g:*row) v=v+volume_hole(g,p);
            return cut ? v:i::bounds(Q(volume))-v;
        };
        b.freeform->mesh=[row,axis](const BRep&){return mesh_holes(*row,axis);};
        return b;
    }
    return {};
}
}
