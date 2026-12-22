// Convex hull of two circles in different planes (route "round"):
//
//   ["round", {"convex_hull": [{"center": c, "normal": n, "radius": r}, {...}]}]
//
// The boundary of the hull consists of segments P1 P2 between a point of each circle where one plane touches both
// circles and leaves both on the same side (a supporting plane): the plane contains the tangents of both circles at P1
// and P2. Along such a segment the tangent plane is fixed: the surface is developable. P1 = C1(t), P2 = C2(s) with
//
//   F(t, s) = (P2 - P1) . (T1(t) x T2(s)) = 0,   (c1 - P1) . m and (c2 - P2) . m of the same sign,
//   m = T1 x (P2 - P1).
//
// The pairs (t, s) form a closed curve. If each circle cuts the plane of the other, each circle has a hidden arc and a
// visible arc (a crease of the hull). The curve then has four special points: two where the two supporting planes at a
// point of C1 coincide (the end of the visible arc of C1, F = F_s = 0) and two for C2 (F = F_t = 0). In between t and
// s both run monotonically; each of the four pieces gives a face: the ruled surface between the piece of C1 and that
// of C2, parametrized with lambda ~ t + s (then t and s are smooth functions, also in the special points). The
// segments P1(lambda) and P2(lambda) are fitted together as a B-spline of degree 7 to 1e-11 of the size (measured);
// the face is their ruled surface. Edges: exact circular arcs and the segments in the special points.
//
// If a circle lies entirely on one side of the plane of the other (its disk is then a face of the hull), the kernel
// still refuses.
#include "blend/rolling_ball.h"
#include "core/types.h"
#include "core/recipe_json.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::rolling_ball {
namespace {
constexpr double pi=3.14159265358979323846;
P one(P a) { double l=norm(a); require(l>0,"envelope: zero direction"); return a/l; }

struct Circle {
    P c,n,e,f;
    double r=0;
    P p(double t) const { return c+(e*dmath::cos(t)+f*dmath::sin(t))*r; }
    P touch(double t) const { return f*dmath::cos(t)-e*dmath::sin(t); }
    P radius(double t) const { return e*dmath::cos(t)+f*dmath::sin(t); }
};

struct Helper {
    Circle a,b;
    double size=1;
    double F(double t,double s) const { return dot(b.p(s)-a.p(t),cross(a.touch(t),b.touch(s))); }
    double Ft(double t,double s) const { return dot(b.p(s)-a.p(t),cross(a.radius(t)*-1.,b.touch(s))); }
    double Fs(double t,double s) const { return dot(b.p(s)-a.p(t),cross(a.touch(t),b.radius(s)*-1.)); }
    bool support(double t,double s) const {
        P m=cross(a.touch(t),b.p(s)-a.p(t));
        double x=dot(m,a.c-a.p(t)),y=dot(m,b.c-b.p(s));
        return x*y>0;
    }
    // Roots of g on [0, 2 pi) by sampling and bisection.
    static std::vector<double> roots(const std::function<double(double)>& g,int n=720) {
        std::vector<double> out;
        double x0=0,g0=g(0);
        for (int i=1;i<=n;++i) {
            double x1=2*pi*i/n,g1=g(x1);
            if (g0==0) out.push_back(x0);
            else if ((g0<0)!=(g1<0) && g1!=0) {
                double lo=x0,hi=x1,glo=g0;
                for (int k=0;k<200 && hi-lo>1e-16*(1+instr::abs(hi));++k) {
                    double m=(lo+hi)/2,gm=g(m);
                    if ((gm<0)==(glo<0)) { lo=m; glo=gm; } else hi=m;
                }
                out.push_back((lo+hi)/2);
            }
            x0=x1; g0=g1;
        }
        return out;
    }
    std::vector<double> s_at(double t) const {
        std::vector<double> out;
        for (double s:roots([&](double s) { return F(t,s); })) if (support(t,s)) out.push_back(s);
        return out;
    }
    std::vector<double> t_at(double s) const {
        std::vector<double> out;
        for (double t:roots([&](double t) { return F(t,s); })) if (support(t,s)) out.push_back(t);
        return out;
    }
    // Newton on F = 0, G = 0.
    template<class G,class Gt,class Gs>
    bool newton(double& t,double& s,G g,Gt gt,Gs gs) const {
        for (int i=0;i<80;++i) {
            double f=F(t,s),h=g(t,s);
            double a11=Ft(t,s),a12=Fs(t,s),a21=gt(t,s),a22=gs(t,s);
            double det=a11*a22-a12*a21;
            if (!(instr::abs(det)>0)) return false;
            double dt=(f*a22-a12*h)/det,ds=(a11*h-a21*f)/det;
            t-=dt; s-=ds;
            if (instr::abs(dt)+instr::abs(ds)<1e-15) return true;
        }
        return instr::abs(F(t,s))<1e-12*size*size;
    }
};

double angle_at(double x,double ref) {
    while (x-ref>pi) x-=2*pi;
    while (x-ref<=-pi) x+=2*pi;
    return x;
}

Circle read(const parameters::W& w) {
    auto number=[](const parameters::W& x) { require(x.kind=='#',"envelope: number expected"); return std::stod(x.s); };
    auto point=[&](const parameters::W* x) {
        require(x && x->kind=='[' && x->a.size()==3,"envelope: point with three numbers expected");
        return P{number(x->a[0]),number(x->a[1]),number(x->a[2])};
    };
    Circle c;
    c.c=point(w.field("center"));
    c.n=one(point(w.field("normal")));
    const auto* r=w.field("radius");
    require(r,"envelope: radius is missing");
    c.r=number(*r);
    require(c.r>0,"envelope: radius must be positive");
    P x=cross(c.n,P{0,0,1});
    if (norm(x)<.5) x=cross(c.n,P{1,0,0});
    // e perpendicular to n, f = n x e; without preference: e along n x z.
    c.e=one(cross(x,c.n));
    c.f=cross(c.n,c.e);
    return c;
}

// Circular arc from C(t0) to C(t1) along the circle (t1 > t0: counter-clockwise about n).
Curve arc_on(const Circle& c,double t0,double t1) {
    return arc(c.c,t1>t0?c.n:c.n*-1.,c.p(t0),c.p(t1));
}
}

Hull envelope(const parameters::W& w) {
    require(w.kind=='[' && w.a.size()==2,"envelope: two circles expected");
    Helper H{read(w.a[0]),read(w.a[1])};
    H.size=std::max({1.,norm(H.a.c),norm(H.b.c),H.a.r,H.b.r});
    require(norm(cross(H.a.n,H.b.n))>1e-9,"envelope: circles in parallel planes not supported yet");
    // Does each circle cut the plane of the other?
    auto cuts=[](const Circle& c,const Circle& v) {
        double h=dot(c.c-v.c,v.n),k=norm(cross(c.n,v.n))*c.r;
        return instr::abs(h)<k;
    };
    require(cuts(H.a,H.b) && cuts(H.b,H.a),
        "envelope: a circle lies on one side of the plane of the other (its disk is then a face): not supported yet");
    // Visible arc of C1: the t with supporting planes, one contiguous piece (cyclic).
    const int N=720;
    std::vector<char> view(N);
    for (int i=0;i<N;++i) view[i]=!H.s_at(2*pi*i/N).empty();
    int begin=-1;
    for (int i=0;i<N;++i) if (view[i] && !view[(i+N-1)%N]) { require(begin<0,"envelope: more than one visible arc"); begin=i; }
    require(begin>=0,"envelope: no hidden arc on the first circle");
    int end=begin;
    while (view[(end+1)%N]) end=(end+1)%N;
    // The coincident supporting planes at both ends: F = F_s = 0.
    auto together_t=[&](int i,double& t,double& s) {
        t=2*pi*i/N;
        auto ss=H.s_at(t);
        require(ss.size()==2,"envelope: no two supporting planes next to the end of the visible arc");
        s=(ss[0]+angle_at(ss[1],ss[0]))/2;
        require(H.newton(t,s,[&](double x,double y) { return H.Fs(x,y); },
                     [&](double x,double y) { return (H.Fs(x+1e-7,y)-H.Fs(x-1e-7,y))/2e-7; },
                     [&](double x,double y) { return (H.Fs(x,y+1e-7)-H.Fs(x,y-1e-7))/2e-7; }),
            "envelope: end of the visible arc not found");
    };
    double ta,sa,tb,sb;
    together_t(begin,ta,sa);
    together_t(end,tb,sb);
    tb=angle_at(tb,ta); if (tb<=ta) tb+=2*pi;
    // Visible arc of C2 and its ends: F = F_t = 0.
    std::vector<char> view2(N);
    for (int i=0;i<N;++i) view2[i]=!H.t_at(2*pi*i/N).empty();
    int b2=-1;
    for (int i=0;i<N;++i) if (view2[i] && !view2[(i+N-1)%N]) { require(b2<0,"envelope: more than one visible arc on the second circle"); b2=i; }
    require(b2>=0,"envelope: no hidden arc on the second circle");
    int e2=b2;
    while (view2[(e2+1)%N]) e2=(e2+1)%N;
    auto together_s=[&](int i,double& t,double& s) {
        s=2*pi*i/N;
        auto tt=H.t_at(s);
        require(tt.size()==2,"envelope: no two supporting planes next to the end of the visible arc");
        t=(tt[0]+angle_at(tt[1],tt[0]))/2;
        require(H.newton(t,s,[&](double x,double y) { return H.Ft(x,y); },
                     [&](double x,double y) { return (H.Ft(x+1e-7,y)-H.Ft(x-1e-7,y))/2e-7; },
                     [&](double x,double y) { return (H.Ft(x,y+1e-7)-H.Ft(x,y-1e-7))/2e-7; }),
            "envelope: end of the visible arc not found");
    };
    double tc,sc,td,sd;
    together_s(b2,tc,sc);
    together_s(e2,td,sd);
    // Everything unrolled around (ta, sa): t in [ta, tb], s around sa.
    tc=angle_at(tc,(ta+tb)/2); td=angle_at(td,(ta+tb)/2);
    sb=angle_at(sb,sa); sc=angle_at(sc,sa); sd=angle_at(sd,sa);
    if (sc<sd) { std::swap(sc,sd); std::swap(tc,td); }
    require(ta<tc && tc<tb && ta<td && td<tb && sd<sa && sa<sc,"envelope: unexpected structure of the supporting planes");
    // Four pieces of the curve, each from (t0, s0) to (t1, s1) with t and s monotone.
    struct SmallPiece { double t0,s0,t1,s1; };
    const SmallPiece pieces[4]={{ta,sa,tc,sc},{tc,sc,tb,sb},{ta,sa,td,sd},{td,sd,tb,sb}};
    std::vector<double> special_t={ta,tb,tc,td},special_s={sa,sb,sc,sd};
    const P inner=(H.a.c+H.b.c)/2;
    std::vector<Piece> faces;
    double deviation=0;
    for (const auto& k:pieces) {
        const double Dt=k.t1-k.t0,Ds=k.s1-k.s0;
        // Point at lambda: F = 0 and (t - t0)/Dt + (s - s0)/Ds = 2 lambda; start from a table.
        const int M=2048;
        std::vector<double> T(M+1),S(M+1);
        T[0]=k.t0; S[0]=k.s0; T[M]=k.t1; S[M]=k.s1;
        auto loose=[&](double l,double& t,double& s) {
            for (int i=0;i<100;++i) {
                double f=H.F(t,s),g=(t-k.t0)/Dt+(s-k.s0)/Ds-2*l;
                double a11=H.Ft(t,s),a12=H.Fs(t,s),a21=1/Dt,a22=1/Ds;
                double det=a11*a22-a12*a21;
                require(instr::abs(det)>0,"envelope: degenerate step");
                double dt=(f*a22-a12*g)/det,ds=(a11*g-a21*f)/det;
                t-=dt; s-=ds;
                if (instr::abs(dt)+instr::abs(ds)<1e-15) break;
            }
        };
        for (int i=1;i<M;++i) {
            double t=T[i-1],s=S[i-1];
            // Predict along the previous step.
            if (i>1) { t+=T[i-1]-T[i-2]; s+=S[i-1]-S[i-2]; }
            else { t=k.t0+Dt/M; s=k.s0+Ds/M; }
            loose(double(i)/M,t,s);
            T[i]=t; S[i]=s;
        }
        for (int i=1;i<=M;++i)
            require((T[i]-T[i-1])*Dt>=-1e-12 && (S[i]-S[i-1])*Ds>=-1e-12,"envelope: t or s not monotone along a piece");
        auto point=[&](double l,double& t,double& s) {
            if (l<=0) { t=k.t0; s=k.s0; return; }
            if (l>=1) { t=k.t1; s=k.s1; return; }
            int i=std::min(M-1,int(l*M));
            double x=l*M-i;
            t=T[i]+(T[i+1]-T[i])*x; s=S[i]+(S[i+1]-S[i])*x;
            loose(l,t,s);
        };
        const double bound=1e-11*H.size;
        auto pv=fit_degree([&](double l) {
                              double t,s; point(l,t,s);
                              P p=H.a.p(t),q=H.b.p(s);
                              return std::vector<double>{p.x,p.y,p.z,q.x,q.y,q.z};
                          },
                          [](const std::vector<double>& x,const std::vector<double>& y) {
                              return std::max(norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]}),norm(P{x[3]-y[3],x[4]-y[4],x[5]-y[5]}));
                          },bound,7,2,512);
        require(pv.error<=bound,"envelope: ruled surface not fitted within the bound");
        deviation=std::max(deviation,pv.error);
        Curve k1,k2;
        k1.g=k2.g=pv.g; k1.k=k2.k=pv.knots;
        for (auto& v:pv.poles) { k1.p.push_back({v[0],v[1],v[2]}); k2.p.push_back({v[3],v[4],v[5]}); }
        k1.w.assign(k1.p.size(),1.); k2.w=k1.w;
        k1.p.front()=H.a.p(k.t0); k1.p.back()=H.a.p(k.t1);
        k2.p.front()=H.b.p(k.s0); k2.p.back()=H.b.p(k.s1);
        Piece st;
        st.d.kind=Surface::spline;
        st.d.patch=nurbs::ruled(k1,k2);
        // Boundary: C1 from t0 to t1, segment, C2 from s1 to s0, segment; split in the special points.
        auto pieces_between=[](std::vector<double> at,double x0,double x1) {
            std::vector<double> out={x0};
            std::stable_sort(at.begin(),at.end());
            if (x1>x0) { for (double x:at) if (x>x0+1e-12 && x<x1-1e-12) out.push_back(x); }
            else { for (auto it=at.rbegin();it!=at.rend();++it) if (*it<x0-1e-12 && *it>x1+1e-12) out.push_back(*it); }
            out.push_back(x1);
            return out;
        };
        nurbs::Loop loop;
        auto rt=pieces_between(special_t,k.t0,k.t1);
        for (std::size_t i=1;i<rt.size();++i) loop.push_back(arc_on(H.a,rt[i-1],rt[i]));
        loop.push_back(nurbs::line(H.a.p(k.t1),H.b.p(k.s1)));
        auto rs=pieces_between(special_s,k.s1,k.s0);
        for (std::size_t i=1;i<rs.size();++i) loop.push_back(arc_on(H.b,rs[i-1],rs[i]));
        loop.push_back(nurbs::line(H.b.p(k.s0),H.a.p(k.t0)));
        // Direction: counter-clockwise seen from outside (away from the interior point).
        auto j=st.d.patch(.5,.5);
        P outw=j.p-inner;
        P n=cross(j.du,j.dv);
        st.d.z=one(n);
        st.sense=dot(n,outw)>0;
        P area{};
        P previous=loop.front()(0);
        for (auto& c:loop) for (int i=1;i<=16;++i) { P q=c(i/16.); area=area+cross(previous-j.p,q-j.p); previous=q; }
        if (dot(area,outw)<0) {
            std::reverse(loop.begin(),loop.end());
            for (auto& c:loop) c=nurbs::times(c);
        }
        st.loops.push_back(loop);
        faces.push_back(std::move(st));
    }
    Hull hull=sew(faces);
    hull.deviation=deviation;
    return hull;
}
}
