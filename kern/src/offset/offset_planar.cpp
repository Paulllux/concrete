// Planar geometry for the offset: segments and circular arcs, intersection points, ordering with test points on either
// side of every piece, and loops.
#include "offset/offset_internal.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
double angle(Q v) { return dmath::atan2(v.y,v.x); }
}

double length(Q a) { return dmath::hypot(a.x,a.y); }

Q El::point(double t) const {
    if (t==0) return a;
    if (t==1) return b;
    if (!arc) return a+(b-a)*t;
    double h=h0+dh*t;
    return {c.x+r*dmath::cos(h),c.y+r*dmath::sin(h)};
}
Q El::touch(double t) const {
    if (!arc) { Q d=b-a; return d*(1/noffset::length(d)); }
    double h=h0+dh*t,s=dh>0?1.:-1.;
    return {-dmath::sin(h)*s,dmath::cos(h)*s};
}
double El::length() const { return arc?r*std::abs(dh):noffset::length(b-a); }
double El::param(Q q) const {
    if (!arc) { Q d=b-a; return noffset::dot(q-a,d)/noffset::dot(d,d); }
    double d=angle(q-c)-h0;
    d-=2*pi*std::round((d-dh/2)/(2*pi));
    return d/dh;
}
El El::part(Q p,Q q) const {
    El e=*this;
    e.a=p; e.b=q;
    if (arc) {
        double tp=param(p),tq=param(q);
        e.h0=angle(p-c);
        e.dh=dh*(tq-tp);
    }
    return e;
}
El El::times() const {
    El e=*this;
    std::swap(e.a,e.b);
    if (arc) { e.h0=h0+dh; e.dh=-dh; }
    e.around=!around;
    return e;
}
El segment(Q a,Q b) { El e; e.a=a; e.b=b; return e; }
El circular_arc(Q c,double r,Q a,Q b,int sense) {
    El e;
    e.arc=true; e.a=a; e.b=b; e.c=c; e.r=r;
    e.h0=angle(a-c);
    if (length(a-b)<=1e-14*(1+r)) { e.dh=sense*2*pi; return e; }
    double d=angle(b-c)-e.h0;
    if (sense>0) { while (d<=0) d+=2*pi; while (d>2*pi) d-=2*pi; }
    else { while (d>=0) d-=2*pi; while (d<-2*pi) d+=2*pi; }
    e.dh=d;
    return e;
}
double distance(const El& e,Q q) {
    double t=e.param(q);
    if (!e.arc) return length(q-e.point(std::clamp(t,0.,1.)));
    if (t>=0 && t<=1) return std::abs(length(q-e.c)-e.r);
    return std::min(length(q-e.a),length(q-e.b));
}
bool inner(const std::vector<Loop>& loops,Q x) {
    double sum=0;
    auto chord=[&](Q p,Q q) { return dmath::atan2(cross(p-x,q-x),dot(p-x,q-x)); };
    for (auto& l:loops) for (auto& e:l) {
        if (!e.arc) { sum+=chord(e.a,e.b); continue; }
        int k=std::max(1,int(std::ceil(std::abs(e.dh)/(pi/2))));
        Q p=e.a;
        for (int i=1;i<=k;++i) {
            Q q=i==k?e.b:e.point(double(i)/k);
            double h=chord(p,q);
            if (length(x-e.c)<e.r) {
                double sx=cross(q-p,x-p),sc=cross(q-p,e.c-p);
                if (sx*sc<0) h+=e.dh>0?2*pi:-2*pi;
            }
            sum+=h;
            p=q;
        }
    }
    return std::abs(std::round(sum/(2*pi)))>0;
}
double edge_distance(const std::vector<Loop>& loops,Q x) {
    double d=1e300;
    for (auto& l:loops) for (auto& e:l) d=std::min(d,distance(e,x));
    return d;
}
double surface_area(const Loop& l) {
    double s=0;
    for (auto& e:l) {
        s+=cross(e.a,e.b)/2;
        if (e.arc) s+=e.r*e.r/2*(e.dh-dmath::sin(e.dh));
    }
    return s;
}

void intersection_points(const El& A,const El& B,std::vector<Cut>& out,double tol,bool unbounded) {
    const double la=std::max(A.length(),1e-300),lb=std::max(B.length(),1e-300);
    auto append=[&](Q p) {
        // An end point within tol: take the end point itself (a seam between two candidates).
        for (Q e:{A.a,A.b,B.a,B.b}) if (length(p-e)<=tol) { p=e; break; }
        double ta=A.param(p),tb=B.param(p);
        if (!unbounded) {
            if (ta<-tol/la || ta>1+tol/la || tb<-tol/lb || tb>1+tol/lb) return;
            ta=std::clamp(ta,0.,1.); tb=std::clamp(tb,0.,1.);
            if (length(p-A.a)<=tol) ta=0;
            if (length(p-A.b)<=tol && !(A.arc && std::abs(A.dh)>2*pi-1e-12)) ta=1;
            if (length(p-B.a)<=tol) tb=0;
            if (length(p-B.b)<=tol && !(B.arc && std::abs(B.dh)>2*pi-1e-12)) tb=1;
        }
        out.push_back({ta,tb,p});
    };
    if (!A.arc && !B.arc) {
        Q d1=A.b-A.a,d2=B.b-B.a;
        double den=cross(d1,d2);
        if (std::abs(den)>1e-13*la*lb) {
            Q w=B.a-A.a;
            double t=cross(w,d2)/den;
            append(A.a+d1*t);
            return;
        }
        if (std::abs(cross(B.a-A.a,d1))/la>tol) return;
        for (Q p:{A.a,A.b,B.a,B.b}) append(p);
        return;
    }
    if (A.arc!=B.arc) {
        const El& L=A.arc?B:A;
        const El& C=A.arc?A:B;
        Q d=L.b-L.a;
        double l=length(d);
        Q u=d*(1/l);
        double s0=dot(C.c-L.a,u),h=cross(u,C.c-L.a);
        Q f=L.a+u*s0;
        if (std::abs(h)>C.r+tol) return;
        double w2=C.r*C.r-h*h;
        if (std::abs(std::abs(h)-C.r)<=tol || w2<=0) { append(f); return; }
        double w=std::sqrt(w2);
        append(f-u*w);
        append(f+u*w);
        return;
    }
    Q dc=B.c-A.c;
    double D=length(dc);
    if (D<=tol) {
        if (std::abs(A.r-B.r)>tol) return;
        for (Q p:{A.a,A.b,B.a,B.b}) append(p);
        return;
    }
    if (D>A.r+B.r+tol || D<std::abs(A.r-B.r)-tol) return;
    double x=(D*D+A.r*A.r-B.r*B.r)/(2*D),h2=A.r*A.r-x*x;
    Q base=A.c+dc*(x/D);
    if (h2<=tol*tol) { append(base); return; }
    double h=std::sqrt(h2);
    Q n{-dc.y/D,dc.x/D};
    append(base-n*h);
    append(base+n*h);
}

int test_category(const std::function<bool(Q)>& in,const El& e,double t0,double t1,double test) {
    const double tm=(t0+t1)/2;
    test=std::min(test,1e-3*e.length()*(t1-t0));
    Q m=e.point(tm),t=e.touch(tm),t_now{-t.y,t.x};
    bool L=in(m+t_now*test),R=in(m-t_now*test);
    return L==R?0:L?1:-1;
}
std::vector<El> orders(const std::vector<El>& raw,const std::function<bool(Q)>& in,double tol,double test) {
    return orders(raw,[&](const El& e,double t0,double t1) { return test_category(in,e,t0,t1,test); },tol);
}
std::vector<El> orders(const std::vector<El>& raw,const Category& category,double tol) {
    struct Sp { double t; Q p; };
    const std::size_t n=raw.size();
    std::vector<std::vector<Sp>> sp(n);
    for (std::size_t i=0;i<n;++i) { sp[i].push_back({0,raw[i].a}); sp[i].push_back({1,raw[i].b}); }
    std::vector<Cut> s;
    for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j) {
        s.clear();
        intersection_points(raw[i],raw[j],s,tol);
        for (auto& x:s) { sp[i].push_back({x.ta,x.p}); sp[j].push_back({x.tb,x.p}); }
    }
    std::vector<El> out;
    for (std::size_t i=0;i<n;++i) {
        const El& e=raw[i];
        const double len=e.length();
        if (len<=tol) continue;
        auto& v=sp[i];
        std::stable_sort(v.begin(),v.end(),[](const Sp& x,const Sp& y) { return x.t<y.t; });
        std::vector<Sp> w;
        for (auto& x:v) {
            if (!w.empty() && (x.t-w.back().t)*len<=tol) {
                if (x.t==1) w.back()=x; // the end point wins
                continue;
            }
            w.push_back(x);
        }
        for (std::size_t k=0;k+1<w.size();++k) {
            const double t0=w[k].t,t1=w[k+1].t;
            if ((t1-t0)*len<=tol) continue;
            El d=e;
            d.a=w[k].p; d.b=w[k+1].p;
            if (e.arc) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(t1-t0); }
            int z=category(e,t0,t1);
            if (z) out.push_back(z>0?d:d.times());
        }
    }
    // Double pieces (coincident candidates) once; two opposite coincident pieces bound nothing (a region without
    // thickness) and both drop out.
    std::vector<El> single;
    std::vector<char> away;
    for (auto& e:out) {
        bool is_double=false;
        for (std::size_t k=0;k<single.size() && !is_double;++k) {
            const El& f=single[k];
            if (length(e.point(.5)-f.point(.5))>tol) continue;
            if (length(e.a-f.a)<=tol && length(e.b-f.b)<=tol) is_double=true;
            else if (length(e.a-f.b)<=tol && length(e.b-f.a)<=tol) { is_double=true; away[k]=1; }
        }
        if (!is_double) { single.push_back(e); away.push_back(0); }
    }
    std::vector<El> rest;
    for (std::size_t k=0;k<single.size();++k) if (!away[k]) rest.push_back(single[k]);
    return rest;
}

std::vector<Loop> loops(std::vector<El> s,double tol) {
    std::vector<Loop> out;
    std::vector<char> used(s.size(),0);
    for (std::size_t i=0;i<s.size();++i) {
        if (used[i]) continue;
        used[i]=1;
        Loop l{s[i]};
        const Q begin=s[i].a;
        for (std::size_t step=0;;++step) {
            require(step<=s.size(),"offset: loop in the section does not close");
            Q end=l.back().b;
            if (length(end-begin)<=tol) break;
            Q back=l.back().touch(1)*-1.;
            const double ht=angle(back);
            int best=-1;
            double rotate=1e300;
            for (std::size_t j=0;j<s.size();++j) {
                if (used[j] || length(s[j].a-end)>tol) continue;
                double d=ht-angle(s[j].touch(0));
                while (d<=1e-12) d+=2*pi;
                while (d>2*pi+1e-12) d-=2*pi;
                if (d<rotate) { rotate=d; best=int(j); }
            }
            require(best>=0,"offset: open loop in the section");
            used[best]=1;
            l.push_back(s[best]);
        }
        out.push_back(std::move(l));
    }
    return out;
}

std::vector<El> split(const El& e,const std::vector<Q>& points,double tol) {
    const double len=e.length();
    std::vector<std::pair<double,Q>> t;
    for (Q p:points) {
        if (length(p-e.a)<=tol || length(p-e.b)<=tol || distance(e,p)>tol) continue;
        double s=e.param(p);
        if (s*len<=tol || (1-s)*len<=tol) continue;
        t.push_back({s,p});
    }
    if (t.empty()) return {e};
    std::stable_sort(t.begin(),t.end(),[](auto& x,auto& y) { return x.first<y.first; });
    std::vector<El> out;
    double t0=0;
    Q p0=e.a;
    for (auto& [s,p]:t) {
        if ((s-t0)*len<=tol) continue;
        El d=e; d.a=p0; d.b=p;
        if (e.arc) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(s-t0); }
        out.push_back(d);
        t0=s; p0=p;
    }
    El d=e; d.a=p0;
    if (e.arc) { d.h0=e.h0+e.dh*t0; d.dh=e.dh*(1-t0); }
    out.push_back(d);
    return out;
}
}
