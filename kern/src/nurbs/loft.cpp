// Lofts and sweeps along guides as NURBS: ruled walls, spirals and rational normal frames.
#include "nurbs/nurbs.h"
#include <complex>
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
using Points=std::vector<P>;

Loop polygon(const Points& p) {
    Loop l;
    for (std::size_t i=0;i<p.size();++i) l.push_back(line(p[i],p[(i+1)%p.size()]));
    return l;
}

Points rectangle(P a) {
    return {{-a.x,-a.y,a.z},{a.x,-a.y,a.z},{a.x,a.y,a.z},{-a.x,a.y,a.z}};
}

// Every guide follows one corner of the section. The parameter along all guides is the same. Equal weights give
// straight transverse connections.
void ruled_walls(Solid& b,const std::vector<Curve>& guide) {
    Points begin,end;
    for (std::size_t i=0;i<guide.size();++i) {
        const auto& g=guide[i];
        begin.push_back(g.p.front());
        end.push_back(g.p.back());
        b.append(ruled(guide[(i+1)%guide.size()],g));
    }
    b.face(times(polygon(begin)));
    if (!std::all_of(end.begin(),end.end(),[&](P x){return x==end.front();}))
        b.face(polygon(end));
}

// Prove positive half widths from the Bernstein coefficients. Only the last section may shrink to a point.
bool positive(Row a,int depth) {
    if (a.front()<=0 || a.back()<0) return false;
    if (*std::min_element(a.begin(),a.end())>=0) return true;
    if (!depth) return false;
    Row left{a.front()};
    for (std::size_t n=a.size()-1;n;n--) {
        for (std::size_t j=0;j<n;++j) a[j]=(a[j]+a[j+1])/2;
        left.push_back(a.front());
    }
    return positive(a,depth-1) && positive(left,depth-1);
}

void mirror_guide(Solid& b,const Row& xyz) {
    require(xyz.size()%3==0 && xyz.size()>=6 && xyz.size()<=48,"expected a Bezier guide of degree 1 to 15");
    std::array<Points,4> angles;
    Row x,y;
    for (std::size_t i=0;i<xyz.size();i+=3) {
        require(!i || xyz[i+2]>xyz[i-1],"rise of the loft guide not proven");
        x.push_back(xyz[i]);
        y.push_back(xyz[i+1]);
        const auto p=rectangle({x.back(),y.back(),xyz[i+2]});
        for (int j=0;j<4;++j) angles[j].push_back(p[j]);
    }
    require((x.back()==0)==(y.back()==0) && positive(x,14) && positive(y,14),
        "the loft needs positive widths up to a possible apex");
    std::vector<Curve> guide;
    for (const auto& p:angles) guide.push_back(bezier(p));
    ruled_walls(b,guide);
}

// On every part of the spiral approximate the rotation exp(i*x) around the middle. For |x| <= pi/6 the
// remainder after degree 11 is bounded by (pi/6)^12/12! < 1e-12. Horner in Bernstein form, followed by the
// product with the linear change of radius and height.
} // namespace
Curve spiral(P a,P z,double angle) {
    using C=std::complex<double>;
    // Unit rotation exp(i*x) with dmath (std::polar uses the platform's cos and sin).
    const auto rotate=[](double x) { return C(dmath::cos(x),dmath::sin(x)); };
    constexpr int g=12;
    require(std::abs(angle)/(pi_d/3)<=(128-1)/g,"too many knots for spiral guide");
    const int n=std::max(1,int(std::ceil(std::abs(angle)/(pi_d/3))));
    const double h=angle/(2*n);
    std::array<C,g> r{};
    r[0]=1;
    for (int m=1;m<g;++m) {
        for (int j=m;j>=0;--j) {
            const C left=j ? r[j-1]*double(j) : C{};
            r[j]=1.+C(0,h/(m*(g-m)))*(left-r[j]*double(m-j));
        }
    }
    Curve k{g,Row(g+1,0),{},{}};
    for (int i=0;i<n;++i) {
        const double t=double(i)/n,u=double(i+1)/n;
        const P p=a*(1-t)+z*t,q=a*(1-u)+z*u;
        const C middle=rotate(angle*(t+u)/2);
        for (int j=i?1:0;j<=g;++j) {
            const double v=double(j)/g;
            C xy{};
            if (j<g) xy+=C(p.x,p.y)*r[j]*(1-v);
            if (j>0) xy+=C(q.x,q.y)*r[j-1]*v;
            xy*=middle;
            if (j==0) xy=C(p.x,p.y)*rotate(angle*t);
            if (j==g) xy=C(q.x,q.y)*rotate(angle*u);
            k.p.push_back({xy.real(),xy.imag(),p.z*(1-v)+q.z*v});
        }
        k.k.insert(k.k.end(),g,u);
    }
    k.k.push_back(1);
    k.w.assign(k.p.size(),1);
    return k;
}

namespace {
void rotate_loft(Solid& b,const Row& dims,const Row& axis) {
    require(dims.size()==4 && *std::min_element(dims.begin(),dims.end())>0 && axis.size()==2 &&
        axis[0]>0,"invalid rectangles or height for twisted loft");
    const auto p=rectangle({dims[0]/2,dims[1]/2,0}),q=rectangle({dims[2]/2,dims[3]/2,axis[0]});
    std::vector<Curve> guide;
    for (int i=0;i<4;++i) guide.push_back(spiral(p[i],q[i],axis[1]*pi_d/180));
    ruled_walls(b,guide);
}

// Outward unit normal of the i-th side of a horizontal polygon traversed counterclockwise.
P normal(const Points& p,std::size_t i) {
    const P d=p[(i+1)%p.size()]-p[i];
    return P{d.y,-d.x,0}/norm(d);
}

// Convex hull of two convex polygons in parallel planes. Connect every side to the support point or the whole
// support side above it. The second pass adds the remaining triangles.
void envelope(Solid& b,const Points& lower,const Points& upper) {
    b.face(times(polygon(lower)));
    b.face(polygon(upper));
    auto sides=[&](const Points& p,const Points& q,bool back){
        for (std::size_t i=0;i<p.size();++i) {
            const P n=normal(p,i);
            std::size_t j=0;
            for (std::size_t k=1;k<q.size();++k) if (dot(n,q[k]-q[j])>0) j=k;
            auto support=[&](std::size_t k){return std::abs(dot(n,q[k]-q[j]))<1e-12;};
            const std::size_t a=(j+q.size()-1)%q.size(),z=(j+1)%q.size();
            Points face{p[i],p[(i+1)%p.size()]};
            if (back) {
                if (support(a) || support(z)) continue;
                std::swap(face[0],face[1]);
            }
            if (support(z)) face.push_back(q[z]);
            face.push_back(q[j]);
            if (support(a)) face.push_back(q[a]);
            b.face(polygon(face));
        }
    };
    sides(lower,upper,false);
    sides(upper,lower,true);
}

// Rational arc with unit directions a and z, angle smaller than pi.
Curve arc(P c,double r,P a,P z) {
    const double w=norm(a+z)/2;
    require(w>1e-4,"arc too large for a single rational Bezier");
    return bezier({c+a*r,c+(a+z)*(r/(2*w*w)),c+z*r},{1,w,1});
}

void envelope(Solid& b,const Points& lower,P center,double radius) {
    b.face(times(polygon(lower)));
    Loop upper;
    for (std::size_t i=0;i<lower.size();++i) {
        const auto j=(i+1)%lower.size();
        const auto k=arc(center,radius,normal(lower,i),normal(lower,j));
        b.face(polygon({lower[i],lower[j],k.p.front()}));
        auto top=k;
        std::fill(top.p.begin(),top.p.end(),lower[j]);
        b.append(ruled(top,k));
        upper.push_back(k);
    }
    b.face(upper);
}

void transition(Solid& b,const Row& foot,const Row& top,bool round) {
    require(foot.size()==1 && foot.front()>0 && top.size()==(round?2u:3u) &&
        top.front()>0 && top.back()>0,"invalid profiles for hull");
    const auto lower=rectangle({foot[0]/2,foot[0]/2,0});
    const double r=top.front(),h=top.back();
    if (round) envelope(b,lower,{0,0,h},r);
    else {
        const double c=top[1];
        require(c>0 && c<r,"chamfer does not give an octagon");
        envelope(b,lower,{{-c,-r,h},{c,-r,h},{r,-c,h},{r,c,h},
                          {c,r,h},{-c,r,h},{-r,c,h},{-r,-c,h}});
    }
}

// Product of two polynomials in Bernstein form. Multiplying by the constant 1 in degree n raises the degree by
// n.
double choose(int n,int k) {
    double r=1;
    for (int i=1;i<=k;++i) r=r*(n-i+1)/i;
    return r;
}

template<class T>
std::vector<T> mul(const std::vector<T>& a,const Row& b) {
    const int m=int(a.size())-1,n=int(b.size())-1;
    std::vector<T> out(m+n+1);
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        out[i+j]=out[i+j]+a[i]*(b[j]*choose(m,i)*choose(n,j)/choose(m+n,i+j));
    return out;
}

// Rational normal frame of a cubic Bézier with polynomial speed. The center and both unit vectors have the same
// denominator. This makes the sweep of every rational profile arc a tensor product without approximation in the
// path or profile direction.
struct System {
    Points c,u,v;
    Row w;

    explicit System(const Points& p,bool face) {
        Points d;
        for (int i=0;i<3;++i) d.push_back((p[i+1]-p[i])*3);
        const double a=norm(d[0]),z=norm(d[2]);
        const Row s{a,dot(d[0],d[1])/a,z};
        const double tol=1e-13*std::min(a*a,z*z);
        // The five coefficients of d.d and s², of which three already agree by the choice of s.
        require(s[1]>=0 && std::abs(dot(d[1],d[2])-s[1]*z)<=tol &&
            std::abs(dot(d[0],d[2])+2*dot(d[1],d[1])-a*z-2*s[1]*s[1])<=tol,
            "the normal sweep needs a cubic Bezier with quadratic speed");
        if (face) {
            w=s;
            for (int i=0;i<3;++i) {
                u.push_back({-d[i].y,d[i].x,0});
                v.push_back({0,0,s[i]});
            }
        } else {
            // The half turn about A+d/s sends the fixed unit axis A to the tangent d/s. For x perpendicular to
            // A the numerator becomes (sA+d)(d.x)-s(s+A.d)x with denominator s(s+A.d).
            const P axis=d[0]/a+d[2]/z;
            require(norm(axis)>1e-8,"opposite end directions of the normal sweep");
            const P A=axis/norm(axis);
            const P transverse=cross(A,std::abs(A.z)<.7 ? P{0,0,1} : P{1,0,0});
            const P x=transverse/norm(transverse),y=cross(A,x);
            Points h;
            Row dx,dy,ds;
            for (int i=0;i<3;++i) {
                h.push_back(A*s[i]+d[i]);
                dx.push_back(dot(d[i],x));
                dy.push_back(dot(d[i],y));
                ds.push_back(s[i]+dot(d[i],A));
            }
            w=mul(s,ds);
            u=mul(h,dx);
            v=mul(h,dy);
            for (std::size_t i=0;i<w.size();++i) {
                u[i]=u[i]-x*w[i];
                v[i]=v[i]-y*w[i];
            }
        }
        const Row one(p.size(),1);
        c=mul(p,w);
        u=mul(u,one);
        v=mul(v,one);
        w=mul(w,one);
        const double scale=*std::max_element(w.begin(),w.end());
        for (std::size_t i=0;i<w.size();++i) {
            require(w[i]>=scale*1e-3,"insufficiently separated weights of the normal sweep");
            c[i]=c[i]/w[i];
            u[i]=u[i]/w[i];
            v[i]=v[i]/w[i];
            w[i]/=scale;
        }
    }

    Patch carry(const Curve& k) const {
        const int g=int(w.size())-1;
        Row knots(g+1,0);
        knots.insert(knots.end(),g+1,1);
        Patch l{k.g,g,k.k,knots,{},{}};
        for (std::size_t i=0;i<k.p.size();++i) {
            l.p.emplace_back();
            l.w.emplace_back();
            for (std::size_t j=0;j<w.size();++j) {
                l.p.back().push_back(c[j]+u[j]*k.p[i].x+v[j]*k.p[i].y);
                l.w.back().push_back(w[j]*k.w[i]);
            }
        }
        return l;
    }
};

void normal_sweep(Solid& b,const Row& xyz,const Row& size,bool round) {
    require(size.size()==1 && size[0]>0 && xyz.size()==12,
        "expected circle or square on cubic Bezier");
    const double r=round ? size[0] : size[0]/2;
    Points p;
    std::vector<spline11::V> path;
    bool face=true;
    for (int i=0;i<12;i+=3) {
        face=face && xyz[i+2]==xyz[2];
        p.push_back({xyz[i],xyz[i+1],xyz[i+2]});
        path.push_back({xyz[i],xyz[i+1],xyz[i+2]});
    }
    require(face || round,"a square needs a horizontal normal path");
    spline11::check_normal_path(path,r);
    const System system(p,face);
    Loop profile;
    if (round) {
        const P axis[]={{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}};
        for (int i=0;i<4;++i) profile.push_back(arc({},r,axis[i],axis[(i+1)%4]));
        profile={chain(profile)};
    } else profile=polygon(rectangle({r,r,0}));
    Loop begin,end;
    for (const auto& k:profile) {
        const auto l=system.carry(k);
        if (!round && k.p[0].y==k.p[1].y)
            b.face({edge(l,0),edge(l,1),edge(l,2),edge(l,3)});
        else b.append(l);
        begin.push_back(edge(l,0));
        end.push_back(times(edge(l,2)));
    }
    b.face(times(begin));
    b.face(end);
}
} // namespace

void guides(Solid& b,const spline11::Command& o) {
    const auto& r=o.sizes;
    if (o.kind=="normal") {
        const bool round=r.count("radius")!=0;
        require(r.size()==2 && r.count("bezier_xyz") && (round || r.count("square")),
            "unknown profile or path of normal sweep");
        normal_sweep(b,r.at("bezier_xyz"),r.at(round?"radius":"square"),round);
        return;
    }
    require(o.kind=="loft","unknown operation with guides");
    if (r.size()==1 && r.count("rectangle_mirror_bezier"))
        mirror_guide(b,r.at("rectangle_mirror_bezier"));
    else if (r.size()==2 && r.count("rectangle_linear") && r.count("height_twist"))
        rotate_loft(b,r.at("rectangle_linear"),r.at("height_twist"));
    else if (r.size()==2 && r.count("hull_square") && (r.count("circle") || r.count("octagon"))) {
        const bool round=r.count("circle")!=0;
        transition(b,r.at("hull_square"),r.at(round?"circle":"octagon"),round);
    } else throw Unsupported("unknown combination of loft profiles");
}
} // namespace wkern::nurbs
