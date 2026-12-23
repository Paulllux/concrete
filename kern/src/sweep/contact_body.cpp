// The faces of a solid in polynomial pieces. See contact_body.h.
#include "sweep/contact_body.h"
#include "core/libm.h"
#include "core/threads.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include "core/instr.h"

namespace wkern::body_sweep {
std::vector<double> distinct(const free11::Row& k) {
    std::vector<double> r;
    for (double t:k) if (r.empty() || t>r.back()) r.push_back(t);
    return r;
}
namespace {
// The B-spline basis on the span of k that starts at the distinct knot number `span`: f[i] holds the coefficients of basis
// function first + i in x, with t = mid + half x (the recursion of Cox and de Boor on polynomials instead of numbers).
struct Basis {
    std::size_t first=0;
    double mid=0,half=1;
    std::vector<std::vector<double>> f;
    Basis(const free11::Row& k,int g,int span) {
        const auto t=distinct(k);
        const double a=t.at(std::size_t(span)),b=t.at(std::size_t(span)+1);
        mid=.5*(a+b); half=.5*(b-a);
        std::size_t s=0;                                   // k[s] <= t < k[s+1]
        while (!(k[s]==a && k[s+1]>a)) ++s;
        first=s-std::size_t(g);
        std::vector<std::vector<double>> n{{1.}};          // degree d: functions s-d .. s
        for (int d=1;d<=g;++d) {
            std::vector<std::vector<double>> m(std::size_t(d)+1,std::vector<double>(std::size_t(d)+1,0.));
            for (int i=0;i<=d;++i) {
                const std::size_t j=s-std::size_t(d)+std::size_t(i);   // function j of degree d
                auto add=[&](const std::vector<double>& q,double c0,double c1) {
                    for (std::size_t e=0;e<q.size();++e) { m[std::size_t(i)][e]+=c0*q[e]; m[std::size_t(i)][e+1]+=c1*q[e]; }
                };
                if (i>0) {                                  // (t - k_j) / (k_{j+d} - k_j) N_{j,d-1}
                    const double w=k[j+std::size_t(d)]-k[j];
                    add(n[std::size_t(i)-1],(mid-k[j])/w,half/w);
                }
                if (i<d) {                                  // (k_{j+d+1} - t) / (k_{j+d+1} - k_{j+1}) N_{j+1,d-1}
                    const double w=k[j+std::size_t(d)+1]-k[j+1];
                    add(n[std::size_t(i)],(k[j+std::size_t(d)+1]-mid)/w,-half/w);
                }
            }
            n=std::move(m);
        }
        f=std::move(n);
    }
};
}

SurfaceCell::SurfaceCell(const free11::Patch& l,int iu,int iv):gu(l.gu),gv(l.gv) {
    const Basis bu(l.ku,gu,iu),bv(l.kv,gv,iv);
    box={bu.mid-bu.half,bu.mid+bu.half,bv.mid-bv.half,bv.mid+bv.half};
    a.assign(std::size_t((gu+1)*(gv+1)),{0,0,0,0});
    double wlo=1e300,whi=-1e300;
    for (std::size_t i=0;i<=std::size_t(gu);++i) for (std::size_t j=0;j<=std::size_t(gv);++j) {
        const P p=l.p[bu.first+i][bv.first+j];
        const double w=l.w[bu.first+i][bv.first+j];
        wlo=std::min(wlo,w); whi=std::max(whi,w);
        const double h[4]={w*p.x,w*p.y,w*p.z,w};
        for (std::size_t x=0;x<=std::size_t(gu);++x) for (std::size_t y=0;y<=std::size_t(gv);++y) {
            const double b=bu.f[i][x]*bv.f[j][y];
            for (std::size_t m=0;m<4;++m) a[x*std::size_t(gv+1)+y][m]+=b*h[m];
        }
    }
    rational=wlo!=whi;
    if (!rational) {
        for (auto& q:a) { for (std::size_t m=0;m<3;++m) q[m]/=wlo; q[3]=0; }
        a[0][3]=1;
    }
}

SurfaceCell::SurfaceCell(P c_,P x,P y,P n_,double r,std::array<double,4> rectangle)
    :box(rectangle),kind(r>0?cylinder:plane),c(c_),ex(x),ey(y),n(n_),radius(r) {}

SurfaceCell SurfaceCell::without_pole(P pole,int side) const {
    require(kind==polynomial,"pole of a plane or cylinder");
    SurfaceCell r=*this;
    const std::size_t nu=std::size_t(gu+1),nv=std::size_t(gv+1);
    for (auto& q:r.a) { q[0]-=pole.x*q[3]; q[1]-=pole.y*q[3]; q[2]-=pole.z*q[3]; }
    const bool in_v=side==0 || side==2;
    const double root=side==0 || side==3?-1:1,h=in_v?.5*(box[3]-box[2]):.5*(box[1]-box[0]),k=-root/h;
    const std::size_t lines=in_v?nu:nv,length=in_v?nv:nu;
    for (std::size_t l=0;l<lines;++l) {
        auto at=[&](std::size_t j) -> std::array<double,4>& { return r.a[in_v?l*nv+j:j*nv+l]; };
        for (std::size_t m=0;m<3;++m) {
            double b=0;                                    // Horner's scheme: quotient by (y - root)
            for (std::size_t j=length;j-->0;) { const double q=at(j)[m]; at(j)[m]=b*k; b=q+root*b; }
        }
    }
    return r;
}

Jet2 SurfaceCell::operator()(double u,double v) const {
    if (kind==plane) return {c+ex*u+ey*v,ex,ey,{},{},{}};
    if (kind==cylinder) {
        const auto t=dmath::sincos(u);
        const P e=(ex*t.c+ey*t.s)*radius,d=(ey*t.c-ex*t.s)*radius;
        return {c+e+n*v,d,n,e*-1.,{},{}};
    }
    const double hu=.5*(box[1]-box[0]),hv=.5*(box[3]-box[2]);
    const double x=(u-.5*(box[0]+box[1]))/hu,y=(v-.5*(box[2]+box[3]))/hv;
    // Horner in y per row, then in x: value, first and second derivative together. s[k][l]: d^k/dx^k d^l/dy^l.
    double s[3][3][4]={};
    for (int i=gu;i>=0;--i) {
        double r[3][4]={};
        const auto* q=&a[std::size_t(i*(gv+1))];
        for (int j=gv;j>=0;--j) for (int m=0;m<4;++m) {
            r[2][m]=r[2][m]*y+r[1][m];
            r[1][m]=r[1][m]*y+r[0][m];
            r[0][m]=r[0][m]*y+q[j][std::size_t(m)];
        }
        for (int l=0;l<3;++l) for (int m=0;m<4;++m) {
            s[2][l][m]=s[2][l][m]*x+s[1][l][m];
            s[1][l][m]=s[1][l][m]*x+s[0][l][m];
            s[0][l][m]=s[0][l][m]*x+r[l][m];
        }
    }
    auto pick=[&](int k,int l,double f) { return P{s[k][l][0]*f,s[k][l][1]*f,s[k][l][2]*f}; };
    const double fu=1/hu,fv=1/hv;
    // The second derivatives come out halved.
    Jet2 j{pick(0,0,1),pick(1,0,fu),pick(0,1,fv),pick(2,0,2*fu*fu),pick(1,1,fu*fv),pick(0,2,2*fv*fv)};
    if (!rational) return j;
    const double w=s[0][0][3],wu=s[1][0][3]*fu,wv=s[0][1][3]*fv,wuu=2*s[2][0][3]*fu*fu,wuv=s[1][1][3]*fu*fv,wvv=2*s[0][2][3]*fv*fv;
    const double k=1/w;
    j.p=j.p*k;
    j.u=(j.u-j.p*wu)*k;
    j.v=(j.v-j.p*wv)*k;
    j.uu=(j.uu-j.u*(2*wu)-j.p*wuu)*k;
    j.uv=(j.uv-j.u*wv-j.v*wu-j.p*wuv)*k;
    j.vv=(j.vv-j.v*(2*wv)-j.p*wvv)*k;
    return j;
}

// ---------------------------------------------------------------- one face
namespace {
constexpr double curve_tol=1e-10,curve_loose=2e-8;
P unit(P p) { const double l=norm(p); require(l>0,"zero direction on a face"); return p/l; }
double angle_between(P a,P b) { return dmath::atan2(norm(cross(a,b)),dot(a,b)); }
std::array<double,3> three(P p) { return {p.x,p.y,p.z}; }

// A curve by its arc length s: t(s), from its derivative at t. borders: where the curve is not smooth.
class ByLength {
public:
    template<class D> ByLength(const D& derivative,const std::vector<double>& borders) {
        speed=[derivative](double t) { return norm(derivative(t)); };
        at.push_back(borders[0]);
        sum.push_back(0);
        for (std::size_t i=0;i+1<borders.size();++i) for (int j=1;j<=parts;++j) {
            const double b=j==parts?borders[i+1]:borders[i]+(borders[i+1]-borders[i])*j/parts;
            sum.push_back(sum.back()+length(at.back(),b));
            at.push_back(b);
            if (j==parts) border.push_back(sum.back());
        }
    }
    double total() const { return sum.back(); }
    std::vector<double> border{0};                           // the lengths at the borders
    double operator()(double s) const {
        const auto i=std::min(std::max<std::size_t>(std::size_t(std::upper_bound(sum.begin(),sum.end(),s)-sum.begin()),1),sum.size()-1)-1;
        double t=at[i]+(at[i+1]-at[i])*(s-sum[i])/(sum[i+1]-sum[i]);
        for (int it=0;it<12;++it) {
            const double d=(s-sum[i]-length(at[i],t))/speed(t);
            t=std::min(std::max(t+d,at[i]),at[i+1]);
            if (instr::abs(d)<1e-15*(at.back()-at.front())) break;
        }
        return t;
    }
private:
    static constexpr int parts=4;
    std::function<double(double)> speed;
    std::vector<double> at,sum;
    double length(double a,double b) const {                 // Gauss-Legendre with 8 points
        constexpr double x[4]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
        constexpr double w[4]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
        const double m=.5*(a+b),h=.5*(b-a);
        double s=0;
        for (int i=0;i<4;++i) s+=w[i]*(speed(m-h*x[i])+speed(m+h*x[i]));
        return s*h;
    }
};
}

FaceSurface::FaceSurface(const nurbs::Field& f):flip(f.around?-1:1) {
    const auto& l=f.patch;
    if (!l.gu) {
        require(!(f.radius>0),"envelope: face on an unlimited cylinder");
        const P n=unit(f.n);
        const double w=1e6;                      // the chart of a plane: larger than any solid
        is_flat=true;
        P x=instr::abs(n.x)<.6?P{1,0,0}:P{0,1,0};
        x=unit(x-n*dot(x,n));
        flip=1;
        knots={std::vector<double>{-w,w},std::vector<double>{-w,w}};
        cells.emplace_back(f.c,x,cross(n,x),n,0,std::array<double,4>{-w,w,-w,w});
        return;
    }
    own={distinct(l.ku),distinct(l.kv)};
    for (std::size_t i=0;i+1<own[0].size();++i) for (std::size_t j=0;j+1<own[1].size();++j) cells.emplace_back(l,int(i),int(j));
    set_pace(l);
    find_cuts(l);
    if (!f.complete) return;
    for (int s=0;s<4;++s) if (!f.side[std::size_t(s)]) {
        require(pole<0,"envelope: face with two poles");
        pole=s;
    }
    if (pole<0) return;
    tip=place({pole==1?high(0):low(0),pole==2?high(1):low(1)});
    for (const auto& c:cells) tips.push_back(c.without_pole(tip,pole));
}

void FaceSurface::set_pace(const free11::Patch& l) {
    for (std::size_t d=0;d<2;++d) {
        const auto& o=own[1-d];
        const double middle=.5*(o.front()+o.back());
        const ByLength s([&](double t) { const auto j=d?l(middle,t):l(t,middle); return d?j.dv:j.du; },own[d]);
        knots[d]=s.border;
        const double wide=own[d].back()-own[d].front();
        pace[d]=Series<1>::fit([&](double x) { return std::array<double,1>{s(x)}; },knots[d],1e-12*wide,1e-10*wide,"envelope: pace of a patch too uneven");
    }
}

// Seen by arc length, where does the shape jump in its first or second derivative? A knot with four or more continuous derivatives
// never does. The other jumps are measured against the length of the shorter cell beside the knot.
void FaceSurface::find_cuts(const free11::Patch& l) {
    for (std::size_t d=0;d<2;++d) {
        const auto& row=d?l.kv:l.ku;
        const int g=d?l.gv:l.gu;
        for (std::size_t i=1;i+1<own[d].size();++i) {
            const int smooth=g-int(std::count(row.begin(),row.end(),own[d][i]));
            if (smooth>=4) continue;
            const double h=std::min(knots[d][i+1]-knots[d][i],knots[d][i]-knots[d][i-1]);
            bool jump=g<=3,bend=false;           // a cubic never has more than two continuous derivatives
            for (std::size_t c=0;c+1<own[1-d].size() && !jump;++c) for (int s=0;s<=4 && !jump;++s) {
                const double w=own[1-d][c]+(own[1-d][c+1]-own[1-d][c])*s/4.,m=.5*(own[1-d].front()+own[1-d].back());
                P first[2],second[2];
                for (std::size_t side=0;side<2;++side) {
                    auto jet=[&](std::size_t across,double at) {
                        const std::size_t a=i-1+side;
                        const auto& q=cells[d?across*(own[1].size()-1)+a:a*(own[1].size()-1)+across];
                        const Jet2 j=d?q(at,own[d][i]):q(own[d][i],at);
                        return std::pair{d?j.v:j.u,d?j.vv:j.uu};
                    };
                    std::size_t mid=0;
                    while (own[1-d][mid+1]<m) ++mid;
                    const auto [t,tt]=jet(mid,m);       // pace 1 / |t| along the middle line
                    const auto [f,ff]=jet(c,w);
                    const double v=norm(t);
                    first[side]=f/v;
                    second[side]=ff/(v*v)-f*(dot(t,tt)/(v*v*v*v));
                }
                const double scale=std::max(norm(first[0]),1e-3);
                const double turn=norm(first[0]-first[1])/scale,curve=norm(second[0]-second[1])*h/scale;
                jump=turn>1e-6 || curve>1e-5;
                bend=bend || turn>1e-9 || curve>1e-9;
            }
            if (jump || bend) (jump?cuts:bends)[d].push_back(knots[d][i]);
        }
    }
}

FaceSurface::Local FaceSurface::local(Uv q,const Span& s) const {
    if (is_flat) return {0,q[0],q[1],1,1,0,0};
    auto find=[](const std::vector<double>& k,double t,int lo,int hi) {
        const int i=int(std::upper_bound(k.begin(),k.end(),t)-k.begin())-1;
        return std::min(std::max(i,lo),hi);
    };
    Local l;
    l.iu=find(knots[0],q[0],s[0],s[1]);
    l.iv=find(knots[1],q[1],s[2],s[3]);
    l.cell=std::size_t(l.iu)*(knots[1].size()-1)+std::size_t(l.iv);
    std::array<double,1> v,d;
    pace[0](q[0],v,d); l.u=v[0]; l.du=d[0];
    pace[1](q[1],v,d); l.v=v[0]; l.dv=d[0];
    return l;
}

P FaceSurface::place(Uv q) const { const Local l=local(q,whole()); return cells[l.cell](l.u,l.v).p; }

Uv FaceSurface::from_patch(double u,double v) const {
    Uv r;
    const double want[2]={u,v};
    for (std::size_t d=0;d<2;++d) {
        double a=knots[d].front(),b=knots[d].back();
        for (int i=0;i<50;++i) { const double m=.5*(a+b); (pace[d](m)[0]<want[d]?a:b)=m; }
        r[d]=.5*(a+b);
    }
    return r;
}

FaceSurface::Point FaceSurface::operator()(Uv q,const Span& s) const {
    const Local l=local(q,s);
    const Jet2 j=cells[l.cell](l.u,l.v);
    Point r{j.p,j.u*l.du,j.v*l.dv,{},{},{}};
    // Unit length: the derivatives of the length would jump with the pace of the patch.
    auto finish=[&](P n,P nu,P nv) {
        const double k=flip/norm(n);
        r.n=n*k;
        auto turn=[&](P d) { d=d*k; return d-r.n*dot(r.n,d); };
        r.nu=turn(nu*l.du); r.nv=turn(nv*l.dv);
        return r;
    };
    if (pole<0) return finish(cross(j.u,j.v),cross(j.uu,j.v)+cross(j.u,j.uv),cross(j.uv,j.v)+cross(j.u,j.vv));
    const bool in_v=pole==0 || pole==2;
    const int last=in_v?int(own[1].size())-2:int(own[0].size())-2,i=in_v?l.iv:l.iu;
    if (pole==0 || pole==3?i==0:i==last) {
        // S = tip + rho s: the derivative along the pole is rho times that of s.
        const Jet2 t=tips[l.cell](l.u,l.v);
        const P a=in_v?t.u:j.u,b=in_v?j.v:t.v;
        return finish(cross(a,b),cross(in_v?t.uu:j.uu,b)+cross(a,in_v?j.uv:t.uv),cross(in_v?t.uv:j.uv,b)+cross(a,in_v?j.vv:t.vv));
    }
    const double rho=pole==0?l.v-own[1].front():pole==2?own[1].back()-l.v:pole==3?l.u-own[0].front():own[0].back()-l.u;
    const double d=(pole==0 || pole==3?1:-1)/rho,f=1/rho;
    const P n=cross(j.u,j.v)*f;
    return finish(n,(cross(j.uu,j.v)+cross(j.u,j.uv))*f-(in_v?P{}:n*d),(cross(j.uv,j.v)+cross(j.u,j.vv))*f-(in_v?n*d:P{}));
}

Uv FaceSurface::foot(P p,Uv q,int side) const {
    const auto f=find_foot(p,q,side);
    require(f.has_value(),"envelope: foot of an edge on its face not found");
    return *f;
}
std::optional<Uv> FaceSurface::find_foot(P p,Uv q,int side) const {
    if (is_flat) {
        const Jet2 j=cells[0](0,0);
        return Uv{dot(p-j.p,j.u),dot(p-j.p,j.v)};
    }
    const bool fix_u=side==1 || side==3,fix_v=side==0 || side==2;
    if (side>=0) q[fix_v?1:0]=side==0?low(1):side==1?high(0):side==2?high(1):low(0);
    const double wu=high(0)-low(0),wv=high(1)-low(1);
    for (int it=0;it<40;++it) {
        const Local l=local(q,whole());
        Jet2 s=cells[l.cell](l.u,l.v);
        s.u=s.u*l.du; s.v=s.v*l.dv; s.uu=s.uu*(l.du*l.du); s.uv=s.uv*(l.du*l.dv); s.vv=s.vv*(l.dv*l.dv);
        const P d=p-s.p;
        // Gradient and second derivative of |S - p|^2 / 2; the offset d is tiny at the end, so its share matters far away only.
        const double a=fix_u?1:dot(s.u,s.u)-dot(d,s.uu),b=fix_u || fix_v?0:dot(s.u,s.v)-dot(d,s.uv),c=fix_v?1:dot(s.v,s.v)-dot(d,s.vv);
        const double x=fix_u?0:dot(d,s.u),y=fix_v?0:dot(d,s.v),det=a*c-b*b;
        double du=(x*c-y*b)/det,dv=(y*a-x*b)/det;
        if (!(a>0 && c>0 && det>0)) {
            // Far from the foot the distance need not be convex: a step of Gauss and Newton, which always goes down.
            const double e=fix_u?1:dot(s.u,s.u),f=fix_u || fix_v?0:dot(s.u,s.v),h=fix_v?1:dot(s.v,s.v),k=e*h-f*f;
            require(k>0,"envelope: foot of an edge on its face not regular");
            du=(x*h-y*f)/k; dv=(y*e-x*f)/k;
        }
        const double large=std::max(instr::abs(du)/wu,instr::abs(dv)/wv);
        double k=std::min(1.,.25/std::max(large,1e-300));
        // Both steps go down at first, but a long one can jump over the valley and back for ever: then half of it.
        const auto far=[&](double w) { const P e=p-place({q[0]+w*du,q[1]+w*dv}); return dot(e,e); };
        if (large>1e-6) for (int h=0;h<30 && !(far(k)<dot(d,d));++h) k*=.5;
        q[0]+=k*du; q[1]+=k*dv;
        if (large<(it>8?1e-12:1e-14)) return q;
    }
    return std::nullopt;
}

// ---------------------------------------------------------------- the solid
namespace {
constexpr const char* rough_edge="envelope: edge too rough for its interpolant";
constexpr double exact_tol=2e-12;                      // of what is known to rounding
constexpr double sharp_enough=.05;                     // angle of two faces from which on their intersection is well determined

// The solution of m x = b, symmetric and positive: by the inverse of a three by three matrix.
P solve(const std::array<P,3>& row,P b) {
    const P k=cross(row[1],row[2]);
    const double det=dot(row[0],k);
    require(det!=0,"envelope: three planes without a common point");
    return (k*b.x+cross(row[2],row[0])*b.y+cross(row[0],row[1])*b.z)/det;
}
// The step in the parameters of a face that brings its point nearest to p.
Uv step_to(const FaceSurface::Point& x,P p) {
    const P d=p-x.p;
    const double a=dot(x.u,x.u),b=dot(x.u,x.v),c=dot(x.v,x.v),det=a*c-b*b,e=dot(d,x.u),f=dot(d,x.v);
    require(det>0,"envelope: intersection of two faces at a pole");
    return {(e*c-f*b)/det,(f*a-e*b)/det};
}
// The point on both faces in the plane through c across d: Newton on the three planes. uv: near it, then its parameters.
struct Common { P p; std::array<Uv,2> uv; };
Common common(const FaceSurface& A,const FaceSurface& B,P c,P d,std::array<Uv,2> uv) {
    const FaceSurface* const F[2]={&A,&B};
    P p;
    double last=1e300;
    for (int it=0;it<20;++it) {
        const FaceSurface::Point x[2]={A(uv[0],A.whole()),B(uv[1],B.whole())};
        p=c+solve({x[0].n,x[1].n,d},{dot(x[0].n,x[0].p-c),dot(x[1].n,x[1].p-c),0});
        double off=0;
        for (std::size_t s=0;s<2;++s) {
            const Uv q=step_to(x[s],p);
            for (std::size_t k=0;k<2;++k) uv[s][k]+=q[k];
            off=std::max(off,norm(F[s]->place(uv[s])-p));
        }
        // Quadratic, so once it no longer gets better it is as good as it gets.
        if (off<1e-14 || (off<1e-12 && off>=.5*last)) return {p,uv};
        last=off;
    }
    require(last<1e-10,"envelope: intersection of two faces along an edge not found");
    return {p,uv};
}
}

ContactBody::ContactBody(const nurbs::Solid& g):vertices(g.points) {
    P lo=vertices.at(0),hi=lo;
    for (P p:vertices) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)}; hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    size=.5*norm(hi-lo);
    for (const auto& f:g.fields) faces.emplace_back(f);
    edge_rims(g);
    common_vertices();
    exact_rims();
    loops(g);
    cut_at_kinks();
    smooth_rims();
    normals();
}

// The feet of every edge on its two faces.
void ContactBody::edge_rims(const nurbs::Solid& g) {
    rims.resize(g.edges.size());
    for (std::size_t e=0;e<rims.size();++e) { rims[e].a=int(g.edges[e].a); rims[e].b=int(g.edges[e].b); rims[e].edge=int(e); }
    for (std::size_t f=0;f<g.fields.size();++f) for (const auto& l:g.fields[f].loops) for (int id:l) {
        int& face=rims.at(std::size_t(instr::abs(id))-1).side[id>0?0:1].face;
        require(face<0,"envelope: edge used twice in the same direction");
        face=int(f);
    }
    threads::for_all(rims.size(),[&](std::size_t e) {
        Rim& r=rims[e];
        const auto& k=g.edges[e].curve;
        const ByLength s_of([&](double t) { return k.touch(t).second; },distinct(k.k));
        r.length=s_of.total();
        auto shares=s_of.border;
        for (auto& x:shares) x/=r.length;
        shares.back()=1;
        r.p=Series<3>::fit([&](double t) { return three(k(s_of(t*r.length))); },shares,curve_tol,curve_loose,rough_edge);
        constexpr int n=64;
        for (auto& s:r.side) {
            require(s.face>=0,"envelope: edge with one face");
            const FaceSurface& F=faces[std::size_t(s.face)];
            const auto& v=g.fields[std::size_t(s.face)];
            int side=-1;
            if (v.complete) for (int i=0;i<4;++i) if (instr::abs(v.side[std::size_t(i)])==int(e)+1) side=i;
            Uv at{};
            if (!F.flat() && side<0) {
                nurbs::Chart c(v,r.place(.5));
                c.tol=1e-6;
                const P q=c.uv(r.place(.5));
                at=F.from_patch(q.x,q.y);
            } else if (side>=0) at={.5*(F.low(0)+F.high(0)),.5*(F.low(1)+F.high(1))};
            // The foot of the edge at `to` from the one at `from`. Where the face bends sharply between the two the search does not end on the
            // face; then by way of the middle.
            const auto lands=[&](double t,Uv near) {
                const P p=r.place(t);
                auto f=F.find_foot(p,near,side);
                if (f && !(norm(F.place(*f)-p)<1e-6)) f.reset();
                return f;
            };
            const auto walk=[&](auto&& self,double from,Uv near,double to,int parts)->Uv {
                if (const auto f=lands(to,near)) return *f;
                require(parts>0,"envelope: edge does not lie on its face");
                const double middle=.5*(from+to);
                return self(self,middle,self(self,from,near,middle,parts-1),to,parts-1);
            };
            constexpr int parts=10;
            std::vector<Uv> q(std::size_t(n)+1);           // from the middle outward, each foot starting at the previous one
            q[n/2]=F.foot(r.place(.5),at,side);
            for (int i=n/2+1;i<=n;++i) q[std::size_t(i)]=walk(walk,double(i-1)/n,q[std::size_t(i)-1],double(i)/n,parts);
            for (int i=n/2;i-->0;) q[std::size_t(i)]=walk(walk,double(i+1)/n,q[std::size_t(i)+1],double(i)/n,parts);
            s.uv=Series<2>::fit([&](double t) {
                const int i=std::min(int(t*n),n-1);
                const double x=t*n-i;
                const Uv &a=q[std::size_t(i)],&b=q[std::size_t(i)+1];
                const auto f=lands(t,{a[0]+x*(b[0]-a[0]),a[1]+x*(b[1]-a[1])});
                return f?*f:walk(walk,double(i)/n,a,t,parts);
            },r.p.cut,exact_tol,1e-6,rough_edge);
            for (int i=0;i<=n;++i) {
                const double d=norm(F.place(s.uv(double(i)/n))-r.place(double(i)/n));
                require(d<1e-6,"envelope: edge does not lie on its face");
            }
        }
        double most=0,least=10;
        for (int i=0;i<=n;++i) {
            const double t=double(i)/n;
            P m[2];
            for (int s=0;s<2;++s) { const auto& F=faces[std::size_t(r.side[s].face)]; m[s]=F(r.side[s].uv(t),F.whole()).n; }
            most=std::max(most,angle_between(m[0],m[1]));
            least=std::min(least,angle_between(m[0],m[1]));
        }
        r.smooth=most<smooth_angle;
        const auto on_side=[&](const Rim::Side& s) {
            const auto& v=g.fields[std::size_t(s.face)];
            return v.complete && std::any_of(v.side.begin(),v.side.end(),[&](int k) { return instr::abs(k)==int(e)+1; });
        };
        r.exact=least>sharp_enough && most<free11::pi-sharp_enough && !on_side(r.side[0]) && !on_side(r.side[1]);
    });
}

// The edges of a solid with free faces follow those faces to 1e-8 mm only, and so do its vertices. The envelope of a face that is bent
// towards such an edge is no front any more: its normal no longer stands on it, and the shape of its folds hangs on that. So a vertex is
// the common point of its faces, and of the edges that are not the intersection of two faces, by Newton on their tangent planes;
// where these leave a direction open it stays put in that direction.
void ContactBody::common_vertices() {
    struct Use { int rim,end; };
    std::vector<std::vector<Use>> uses(vertices.size());
    for (std::size_t i=0;i<rims.size();++i) { uses[std::size_t(rims[i].a)].push_back({int(i),0}); uses[std::size_t(rims[i].b)].push_back({int(i),1}); }
    threads::for_all(vertices.size(),[&](std::size_t v) {
        std::map<int,Uv> foot;
        for (const Use& k:uses[v]) for (const auto& s:rims[std::size_t(k.rim)].side) foot.emplace(s.face,s.uv(k.end));
        P p=vertices[v];
        for (int it=0;it<20;++it) {
            std::array<P,3> m{};
            P b;
            auto plane=[&](P n,P at) {
                const double e=dot(n,at-p);
                m[0]=m[0]+n*n.x; m[1]=m[1]+n*n.y; m[2]=m[2]+n*n.z;
                b=b+n*e;
            };
            for (auto& [f,q]:foot) {
                const auto& F=faces[std::size_t(f)];
                const auto x=F(q,F.whole());
                plane(x.n,x.p);
            }
            for (const Use& k:uses[v]) {
                const Rim& r=rims[std::size_t(k.rim)];
                if (r.exact) continue;
                std::array<double,3> x,d;
                r.p(k.end,x,d);
                const auto& F=faces[std::size_t(r.side[0].face)];
                plane(unit(cross(F(foot.at(r.side[0].face),F.whole()).n,P{d[0],d[1],d[2]})),{x[0],x[1],x[2]});
            }
            const double small=1e-9*(m[0].x+m[1].y+m[2].z);
            m[0].x+=small; m[1].y+=small; m[2].z+=small;
            const P step=solve(m,b);
            p=p+step;
            for (auto& [f,q]:foot) {
                const auto& F=faces[std::size_t(f)];
                if (F.pole>=0 && norm(F.place(q)-vertices[v])<1e-6 && norm(cross(F(q,F.whole()).u,F(q,F.whole()).v))<1e-9) continue;
                const Uv d=step_to(F(q,F.whole()),p);
                q[0]+=d[0]; q[1]+=d[1];
            }
            if (norm(step)<1e-14*size) break;
        }
        require(norm(p-vertices[v])<1e-6,"envelope: faces without a common point at a vertex");
        vertices[v]=p;
    });
}

// Every edge from vertex to vertex: where its faces meet at an angle their intersection itself, seen from the edge of the solid; the
// others keep their curve, cut off at the vertices.
void ContactBody::exact_rims() {
    threads::for_all(rims.size(),[&](std::size_t e) {
        Rim& r=rims[e];
        const P a=vertices[std::size_t(r.a)],b=vertices[std::size_t(r.b)];
        const Rim was=r;
        if (r.exact) {
            const FaceSurface &A=faces[std::size_t(r.side[0].face)],&B=faces[std::size_t(r.side[1].face)];
            // The edge of the solid only says where along the intersection a parameter lies: a smooth curve near it says that better.
            const auto along=Series<3>::fit([&](double t) { return was.p(t); },{0,1},1e-6,1e-6,rough_edge);
            const auto first=along(0),last=along(1);
            const P da=a-P{first[0],first[1],first[2]},db=b-P{last[0],last[1],last[2]};
            const auto at=[&](double t) {
                std::array<double,3> x,d;
                along(t,x,d);
                return common(A,B,P{x[0],x[1],x[2]}+da*(1-t)+db*t,unit({d[0],d[1],d[2]}),{was.side[0].uv(t),was.side[1].uv(t)});
            };
            r.p=Series<3>::fit([&](double t) { return three(at(t).p); },along.cut,exact_tol,curve_loose,rough_edge);
            for (std::size_t s=0;s<2;++s) r.side[s].uv=Series<2>::fit([&](double t) { return at(t).uv[s]; },along.cut,exact_tol,curve_loose,rough_edge);
            return;
        }
        // The parameter of the curve nearest to a vertex.
        const auto end=[&](double t,P v) {
            std::array<double,3> x,d;
            was.p(t,x,d);
            const P u{d[0],d[1],d[2]};
            return t+dot(v-P{x[0],x[1],x[2]},u)/dot(u,u);
        };
        const double from=end(0,a),to=end(1,b);
        if (instr::abs(from)+instr::abs(to-1)<1e-14) return;
        const auto cuts=[&](std::vector<double> c) {
            for (double& t:c) t=(t-from)/(to-from);
            c.front()=0; c.back()=1;
            return c;
        };
        r.p=Series<3>::fit([&](double t) { return was.p(from+t*(to-from)); },cuts(was.p.cut),exact_tol,curve_loose,rough_edge);
        for (std::size_t s=0;s<2;++s) r.side[s].uv=Series<2>::fit([&](double t) { return was.side[s].uv(from+t*(to-from)); },cuts(was.side[s].uv.cut),exact_tol,curve_loose,rough_edge);
    });
}

// The panels: every face with its loop, cut at the knots where its surface is rough and through its holes.
void ContactBody::loops(const nurbs::Solid& g) {
    for (std::size_t f=0;f<g.fields.size();++f) {
        const auto& given=g.fields[f].loops;
        std::vector<HalfRims> loop(given.size());
        for (std::size_t i=0;i<given.size();++i) for (int id:given[i]) loop[i].push_back({instr::abs(id)-1,id>0?0:1,id>0?0.:1.,id>0?1.:0.});
        // The outer loop is the one around all others.
        const auto outer=std::find_if(loop.begin(),loop.end(),[&](const HalfRims& a) {
            return std::all_of(loop.begin(),loop.end(),[&](const HalfRims& b) { return &a==&b || around(a,rims[std::size_t(b[0].rim)].side[b[0].side].uv(.5)); });
        });
        require(outer!=loop.end(),"envelope: face without an outer loop");
        std::iter_swap(loop.begin(),outer);
        Panel p{int(f),faces[f].whole(),std::move(loop[0]),{}};
        p.holes.assign(std::make_move_iterator(loop.begin()+1),std::make_move_iterator(loop.end()));
        if (faces[f].pole>=0) {
            // Between the two edges that meet in the pole runs a whole side of the patch.
            for (std::size_t i=0;i<p.loop.size();++i) {
                const HalfRim a=p.loop[i],b=p.loop[(i+1)%p.loop.size()];
                const Uv q=rims[std::size_t(a.rim)].side[a.side].uv(a.to),s=rims[std::size_t(b.rim)].side[b.side].uv(b.from);
                if (instr::abs(q[0]-s[0])+instr::abs(q[1]-s[1])<1e-6) continue;
                Rim r;
                const Rim& e=rims[std::size_t(a.rim)];
                r.a=r.b=a.to>.5?e.b:e.a;
                r.pole=true;
                const P c=vertices[std::size_t(r.a)];
                r.p=Series<3>::fit([&](double) { return three(c); },{0,1},curve_tol,curve_loose,rough_edge);
                r.side[0].face=int(f);
                r.side[0].uv=Series<2>::fit([&](double t) { return Uv{q[0]+t*(s[0]-q[0]),q[1]+t*(s[1]-q[1])}; },{0,1},curve_tol,curve_loose,rough_edge);
                rims.push_back(std::move(r));
                p.loop.insert(p.loop.begin()+std::ptrdiff_t(i)+1,{int(rims.size())-1,0,0.,1.});
                ++i;
            }
            require(p.loop.size()==given[0].size()+1,"envelope: pole of a face not between two edges");
        }
        std::vector<Panel> list{std::move(p)};
        for (double k:faces[f].cuts[0]) cut(list,0,k);
        for (double k:faces[f].cuts[1]) cut(list,1,k);
        open_holes(list);
        for (auto& q:list) panels.push_back(std::move(q));
    }
}

// The vertex at parameter t of a rim, for a cut on the given side. A cut from the other side that ends within a micrometer (two
// smooth faces with the same knot) shares its vertex.
int ContactBody::break_at(int rim,double t,int side) {
    Rim& r=rims[std::size_t(rim)];
    for (auto& b:r.breaks) if (instr::abs(b.t-t)*r.length<1e-3) { b.mask|=1<<side; return int(&b-r.breaks.data()); }
    vertices.push_back(r.place(t));
    const auto at=std::lower_bound(r.breaks.begin(),r.breaks.end(),t,[](const Rim::Break& b,double x) { return b.t<x; });
    const auto number=at-r.breaks.begin();       // before the list moves: an operand of one expression may be taken first or last
    r.breaks.insert(at,{t,int(vertices.size())-1,1<<side});
    return int(number);
}

// Does the loop run around q in the parameters of its face? The boundary as a polygon; meant for points away from it.
bool ContactBody::around(const HalfRims& loop,Uv q) const {
    constexpr int n=32;
    bool in=false;
    Uv a=rims[std::size_t(loop.back().rim)].side[loop.back().side].uv(loop.back().to);
    for (const HalfRim& h:loop) for (int i=0;i<=n;++i) {
        const Uv b=rims[std::size_t(h.rim)].side[h.side].uv(h.from+(h.to-h.from)*i/n);
        if ((a[1]<q[1])!=(b[1]<q[1]) && q[0]<a[0]+(b[0]-a[0])*(q[1]-a[1])/(b[1]-a[1])) in=!in;
        a=b;
    }
    return in;
}

// Every hole gets a line through it, so that all panels have one loop. Of all lines between two corners or turning points of the loops, in either
// direction, the one that opens most holes at most room beside it goes first.
void ContactBody::open_holes(std::vector<Panel>& list) {
    constexpr int n=32;
    std::vector<Panel> ready;
    std::reverse(list.begin(),list.end());       // taken from the back, in the given order
    while (!list.empty()) {
        Panel p=std::move(list.back());
        list.pop_back();
        if (p.holes.empty()) { ready.push_back(std::move(p)); continue; }
        double best=0,at=0;
        int direction=0;
        for (std::size_t d=0;d<2;++d) {
            std::vector<double> stop;
            std::vector<Uv> reach;                   // of every hole in direction d
            auto add=[&](const HalfRims& l) {
                Uv r{1e300,-1e300};
                for (const HalfRim& h:l) {
                    double x[3]={};
                    for (int i=0;i<=n;++i) {
                        x[0]=x[1]; x[1]=x[2];
                        x[2]=rims[std::size_t(h.rim)].side[h.side].uv(h.from+(h.to-h.from)*i/n)[d];
                        r={std::min(r[0],x[2]),std::max(r[1],x[2])};
                        if (i==0 || i==n) stop.push_back(x[2]);
                        if (i>1 && (x[1]-x[0])*(x[2]-x[1])<=0) stop.push_back(x[1]);
                    }
                }
                return r;
            };
            add(p.loop);
            for (const HalfRims& l:p.holes) reach.push_back(add(l));
            std::stable_sort(stop.begin(),stop.end());
            for (std::size_t i=0;i+1<stop.size();++i) {
                const double m=.5*(stop[i]+stop[i+1]);
                const auto opened=std::count_if(reach.begin(),reach.end(),[&](Uv r) { return r[0]<m && m<r[1]; });
                const double score=double(opened)*(stop[i+1]-stop[i]);
                if (score>best) { best=score; at=m; direction=int(d); }
            }
        }
        const std::size_t before=p.holes.size();
        std::vector<Panel> parts;
        parts.push_back(std::move(p));
        if (best>0) cut(parts,direction,at);
        std::size_t after=0;
        for (const Panel& q:parts) after+=q.holes.size();
        require(after<before,"envelope: hole of a face cannot be opened");
        list.insert(list.end(),std::make_move_iterator(parts.rbegin()),std::make_move_iterator(parts.rend()));
    }
    list=std::move(ready);
}

void ContactBody::cut(std::vector<Panel>& list,int direction,double at) {
    std::vector<Panel> out;
    const auto d=std::size_t(direction);
    for (auto& p:list) {
        const FaceSurface& F=faces[std::size_t(p.face)];
        const auto& knots=F.knots[d];
        // Crossings of the loops with the line. A loop corner on the line counts for its outgoing half rim.
        struct Cross { std::size_t half; double t; Uv q; };
        std::vector<Cross> cross_at;
        HalfRims loop;                               // all loops that cross the line
        std::vector<std::size_t> after;          // loop index -> index of the half rim behind it
        std::vector<int> begins;                 // loop index -> crossing number at its start, or -1
        auto add=[&](const HalfRims& one) {          // does it cross?
            const std::size_t start=loop.size(),crossed=cross_at.size();
            for (const HalfRim& h:one) {
                const Rim& r=rims[std::size_t(h.rim)];
                const auto& uv=r.side[h.side].uv;
                auto f=[&](double x) { return uv(h.from+x*(h.to-h.from))[d]-at; };
                constexpr int n=256;
                double t0=0,f0=f(0);
                require(instr::abs(f0)>1e-7,"envelope: vertex of a face on a knot line");
                std::vector<double> roots;
                for (int i=1;i<=n;++i) {
                    const double t1=double(i)/n,f1=f(t1);
                    if ((f0<0)!=(f1<0)) {
                        double a=t0,b=t1;
                        for (int k=0;k<60;++k) { const double m=.5*(a+b); ((f(m)<0)==(f0<0)?a:b)=m; }
                        roots.push_back(.5*(a+b));
                    }
                    t0=t1; f0=f1;
                }
                double from=h.from;
                begins.push_back(-1);
                loop.push_back(h);
                for (double x:roots) {
                    const double t=h.from+x*(h.to-h.from);
                    const auto& b=rims[std::size_t(h.rim)].breaks[std::size_t(break_at(h.rim,t,h.side))];
                    const double exact=b.t;
                    loop.back()={h.rim,h.side,from,exact};
                    loop.push_back({h.rim,h.side,exact,h.to});
                    from=exact;
                    cross_at.push_back({loop.size()-1,exact,rims[std::size_t(h.rim)].side[h.side].uv(exact)});
                    begins.push_back(int(cross_at.size())-1);
                }
            }
            if (cross_at.size()==crossed) { loop.resize(start); begins.resize(start); return false; }
            for (std::size_t i=start;i<loop.size();++i) after.push_back(i+1<loop.size()?i+1:start);
            return true;
        };
        add(p.loop);
        std::vector<HalfRims> whole;                 // holes that do not
        for (const HalfRims& l:p.holes) if (!add(l)) whole.push_back(l);
        if (cross_at.empty()) { out.push_back(std::move(p)); continue; }
        require(cross_at.size()%2==0,"envelope: knot line crosses the loop of a face an odd number of times");
        std::vector<std::size_t> order(cross_at.size());
        std::iota(order.begin(),order.end(),std::size_t(0));
        std::stable_sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b) { return cross_at[a].q[1-d]<cross_at[b].q[1-d]; });
        auto vertex_at=[&](const Cross& c) {
            const Rim& r=rims[std::size_t(loop[c.half].rim)];
            for (const auto& b:r.breaks) if (b.t==c.t) return b.vertex;
            throw Unsupported("envelope: cut without a vertex");
        };
        std::vector<int> partner(cross_at.size()),line(cross_at.size());
        for (std::size_t i=0;i<order.size();i+=2) {
            const std::size_t a=order[i],b=order[i+1];
            Rim r;
            r.a=vertex_at(cross_at[a]);
            r.b=vertex_at(cross_at[b]);
            r.smooth=true;
            const Uv q=cross_at[a].q,s=cross_at[b].q;
            auto uv=[&](double t) { return Uv{q[0]+t*(s[0]-q[0]),q[1]+t*(s[1]-q[1])}; };
            const P pa=vertices[std::size_t(r.a)],pb=vertices[std::size_t(r.b)];
            const P da=pa-F.place(q),db=pb-F.place(s);
            r.p=Series<3>::fit([&](double t) { return three(F.place(uv(t))+da*(1-t)+db*t); },{0,1},curve_tol,curve_loose,rough_edge);
            for (int i2=0;i2<64;++i2) r.length+=norm(r.place((i2+1.)/64)-r.place(i2/64.));
            for (auto& x:r.side) { x.face=p.face; x.uv=Series<2>::fit(uv,{0,1},curve_tol,curve_loose,rough_edge); }
            rims.push_back(std::move(r));
            partner[a]=int(b); partner[b]=int(a);
            line[a]=line[b]=int(rims.size())-1;
        }
        // Walk: along the loop up to the next crossing, then over the line to its partner.
        const int k=int(std::lower_bound(knots.begin(),knots.end(),at)-knots.begin());
        std::vector<bool> done(loop.size(),false);
        const std::size_t first=out.size();
        for (const Cross& c0:cross_at) {
            if (done[c0.half]) continue;
            Panel q{p.face,p.span,{},{}};
            const HalfRim h0=loop[c0.half];
            const bool below=rims[std::size_t(h0.rim)].side[h0.side].uv(.5*(h0.from+h0.to))[d]<at;
            if (k<int(knots.size()) && knots[std::size_t(k)]==at) q.span[std::size_t(2*direction+(below?1:0))]=below?k-1:k;
            for (std::size_t i=c0.half;!done[i];) {
                done[i]=true;
                q.loop.push_back(loop[i]);
                const std::size_t next=after[i];
                const int x=begins[next];
                if (x<0) { i=next; continue; }
                const int y=partner[std::size_t(x)];
                const Rim& r=rims[std::size_t(line[std::size_t(x)])];
                // The line runs up; the lower side (0) sees it from start to end if that is the direction of walking.
                const bool up=r.a==vertex_at(cross_at[std::size_t(x)]);
                q.loop.push_back({line[std::size_t(x)],up?0:1,up?0.:1.,up?1.:0.});
                i=cross_at[std::size_t(y)].half;
            }
            out.push_back(std::move(q));
        }
        for (HalfRims& l:whole) {
            const Uv q=rims[std::size_t(l[0].rim)].side[l[0].side].uv(.5);
            const auto owner=std::find_if(out.begin()+std::ptrdiff_t(first),out.end(),[&](const Panel& o) { return around(o.loop,q); });
            require(owner!=out.end(),"envelope: hole of a face in none of its parts");
            owner->holes.push_back(std::move(l));
        }
    }
    list=std::move(out);
}

// Does the curve, or its normal on one of the sides, change its direction or curvature abruptly at t? Then every piece of the envelope
// beside it needs a corner there.
bool ContactBody::kink(const Rim& r,double t) const {
    if (r.pole) return false;
    const double h=std::min({t,1-t,.02/r.length})/4;
    auto jump=[&](const auto& f) {
        // One-sided first and second differences over 4 steps h.
        const P a[4]={f(t),f(t-h),f(t-2*h),f(t-3*h)},b[4]={a[0],f(t+h),f(t+2*h),f(t+3*h)};
        const double l=h*r.length;
        auto slope=[&](const P* q) { return (q[0]*-11+q[1]*18-q[2]*9+q[3]*2)/(6*l); };
        auto bend=[&](const P* q) { return (q[0]*2-q[1]*5+q[2]*4-q[3])/(l*l); };
        return std::pair{norm(slope(a)+slope(b)),norm(bend(a)-bend(b))};
    };
    const auto [turn,curve]=jump([&](double x) { return r.place(x); });
    return turn>1e-5 || curve>1e-3;
}

// A kink that is a corner on one side only becomes one on the other side as well: a cut from there across the panel. Where that
// cut ends the shape is smooth, so nothing more follows from it.
void ContactBody::cut_at_kinks() {
    for (std::size_t i=0;i<rims.size();++i) for (std::size_t j=0;j<rims[i].breaks.size();++j) for (int s=0;s<2;++s) {
        const Rim::Break b=rims[i].breaks[j];
        if (rims[i].smooth && rims[i].edge<0) continue;
        if (b.mask&(1<<s) || !kink(rims[i],b.t)) continue;
        std::vector<Panel> keep,one;
        for (auto& p:panels) {
            bool here=false;
            for (const auto& h:p.loop) here=here || (h.rim==int(i) && h.side==s && std::min(h.from,h.to)<b.t && b.t<std::max(h.from,h.to));
            (here?one:keep).push_back(std::move(p));
        }
        require(one.size()==1,"envelope: kink of an edge without its panel");
        Uv q,d;
        rims[i].side[s].uv(b.t,q,d);
        const int direction=instr::abs(d[0])>instr::abs(d[1])?0:1;     // across the edge
        cut(one,direction,q[std::size_t(direction)]);
        panels=std::move(keep);
        for (auto& p:one) panels.push_back(std::move(p));
        // By its place: the line can meet the same edge once more, and that vertex comes before this one in the list or after it.
        const auto& now=rims[i].breaks;
        require(std::any_of(now.begin(),now.end(),[&](const Rim::Break& x) { return x.t==b.t && x.mask&(1<<s); }),"envelope: cut at a kink missed it");
    }
}

// The rims again in pieces from vertex to vertex. Where a face changes the pace of its parameters its cut has put a vertex by now, so on
// every piece the feet are smooth, and are solved once more.
void ContactBody::smooth_rims() {
    threads::for_all(rims.size(),[&](std::size_t i) {
        Rim& r=rims[i];
        if (r.edge<0) return;
        std::vector<double> c{0};
        for (const auto& b:r.breaks) c.push_back(b.t);
        c.push_back(1);
        const Rim was=r;
        const FaceSurface* const F[2]={&faces[std::size_t(r.side[0].face)],&faces[std::size_t(r.side[1].face)]};
        const auto at=[&](double t) {
            Common x;
            for (std::size_t s=0;s<2;++s) x.uv[s]=was.side[s].uv(t);
            if (r.exact) {
                std::array<double,3> p,d;
                was.p(t,p,d);
                return common(*F[0],*F[1],{p[0],p[1],p[2]},unit({d[0],d[1],d[2]}),x.uv);
            }
            x.p=was.place(t);
            for (std::size_t s=0;s<2;++s) if (F[s]->pole<0) x.uv[s]=F[s]->foot(x.p,x.uv[s]);
            return x;
        };
        r.p=Series<3>::fit([&](double t) { return three(at(t).p); },c,exact_tol,curve_loose,rough_edge);
        for (std::size_t s=0;s<2;++s) r.side[s].uv=Series<2>::fit([&](double t) { return at(t).uv[s]; },c,exact_tol,1e-6,rough_edge);
    });
}

// One normal per vertex and group of smoothly joined faces, and the normals along the rims that end in them.
void ContactBody::normals() {
    std::map<std::pair<int,int>,std::vector<P>> at;          // (vertex, face): the normals that the rims find there
    std::map<std::pair<int,int>,std::pair<int,int>> up;      // union-find of (vertex, face)
    auto root=[&](std::pair<int,int> k) { while (up.at(k)!=k) k=up.at(k); return k; };
    auto ends=[&](const Rim& r) {
        std::vector<std::pair<double,int>> e{{0.,r.a}};
        for (const auto& b:r.breaks) e.push_back({b.t,b.vertex});
        e.push_back({1.,r.b});
        return e;
    };
    auto raw=[&](const Rim& r,int s,double t) { const auto& F=faces[std::size_t(r.side[s].face)]; return unit(F(r.side[s].uv(t),F.whole()).n); };
    for (const Rim& r:rims) for (const auto& [t,v]:ends(r)) {
        const int sides=r.pole?1:2;
        for (int s=0;s<sides;++s) {
            const std::pair<int,int> k{v,r.side[s].face};
            at[k].push_back(raw(r,s,t));
            up.emplace(k,k);
        }
        // A sharp edge may fade out in a vertex; there its faces are smooth too.
        if (sides==2 && (r.smooth || angle_between(raw(r,0,t),raw(r,1,t))<smooth_angle)) up[root({v,r.side[0].face})]=root({v,r.side[1].face});
    }
    std::map<std::pair<int,int>,int> of_root;
    for (const auto& [k,list]:at) {
        const auto [it,fresh]=of_root.emplace(root(k),int(corners.size()));
        if (fresh) corners.push_back({k.first,{}});
        Corner& c=corners[std::size_t(it->second)];
        for (P n:list) {
            c.n=c.n+n;
            require(angle_between(list[0],n)<smooth_angle,"envelope: a face with two normals at one vertex");
        }
        corner_of[k]=it->second;
    }
    for (Corner& c:corners) c.n=unit(c.n);
    threads::for_all(rims.size(),[&](std::size_t i) {
        Rim& r=rims[i];
        const auto e=ends(r);
        for (int s=0;s<(r.pole || r.smooth?1:2);++s) {
            auto n=[&](double t) { return r.smooth && !r.pole?unit(raw(r,0,t)+raw(r,1,t)):raw(r,s,t); };
            std::vector<double> cuts;
            std::vector<P> d;
            for (const auto& [t,v]:e) {
                cuts.push_back(t);
                d.push_back(corners[std::size_t(corner(v,r.side[s].face))].n-n(t));
                require(norm(d.back())<2*smooth_angle,"envelope: normal of an edge does not meet that of its vertex");
            }
            r.side[s].n=Series<3>::fit([&](double t) {
                std::size_t j=std::size_t(std::upper_bound(cuts.begin(),cuts.end(),t)-cuts.begin());
                j=std::min(std::max<std::size_t>(j,1),cuts.size()-1)-1;
                const double x=(t-cuts[j])/(cuts[j+1]-cuts[j]);
                return three(n(t)+d[j]*(1-x)+d[j+1]*x);
            },cuts,exact_tol,1e-6,"envelope: normal along an edge too rough for its interpolant");
        }
    });
}
}
