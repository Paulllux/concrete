#include "blend/rolling_ball_chart.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include "core/libm.h"

namespace wkern::rolling_ball {
// If the loop passes a pole once (a sector of a cone with its apex, of a sphere with its pole), the index of the first
// sample after that pole, otherwise -1. Across the pole the angle is undetermined: from there the loop runs without a
// jump to just before the pole (a sector of 270 degrees is 270 degrees wide; the short way over the pole made a full
// turn of it).
static long after_one_pole(const std::vector<char>& on_pole,int* poles=nullptr) {
    const std::size_t m=on_pole.size();
    long after=-1;
    int run=0;
    for (std::size_t i=0;i<m;++i) if (!on_pole[i] && on_pole[(i+m-1)%m]) { ++run; after=long(i); }
    if (poles) *poles=run;
    return run==1?after:-1;
}
// The angle u at which a loop leaves a pole that it reached at the angle before. The face takes up the angle between the two: seen from
// outside it lies to the left of a loop, so round an upper pole (rising v leads to it) the angle falls, by up to a full turn, and round a
// lower one it rises.
static double past_pole(int side,bool upper,double before,double u) {
    const double way=upper?side:-side;
    while (way*(before-u)<=0) u-=way*2*pi;
    while (way*(before-u)>2*pi) u+=way*2*pi;
    return u;
}
std::vector<UV> unroll(const Surface& d,bool sense,const nurbs::Loop& l,double ref,int n) {
    std::vector<P> p;
    for (auto& k:l) for (int i=0;i<n;++i) p.push_back(k(double(i)/n));
    const std::size_t m=p.size();
    std::vector<char> op(m);
    for (std::size_t j=0;j<m;++j) op[j]=pole(d,p[j]);
    int poles=0;
    const long after=after_one_pole(op,&poles);
    const std::size_t begin=after<0?0:std::size_t(after);
    std::vector<UV> r(m);
    double vu=ref,vv=0;
    bool first=true,upper=false,placed=false; // placed: has it an angle of its own yet, or only the reference (it starts in a pole)
    for (std::size_t s=0;s<m;++s) {
        const std::size_t j=(begin+s)%m;
        auto q=param(d,p[j]);
        const std::size_t before=(j+m-1)%m;
        q.u=op[j]?vu:poles>1 && placed && op[before]?past_pole(sense?1:-1,upper,vu,q.u):rotate_at(q.u,vu);
        if (d.kind==Surface::torus) { if (!first) q.v=rotate_at(q.v,vv); }
        if (op[j] && !op[before]) upper=q.v>vv;
        vu=q.u; vv=q.v; first=false; placed=placed || !op[j];
        r[j]=q;
    }
    return r;
}
double circuit(const Surface& d,const nurbs::Loop& l) {
    const int n=24;
    std::vector<char> op;
    std::vector<double> angle;
    for (auto& k:l) for (int i=0;i<n;++i) {
        P p=k(double(i)/n);
        op.push_back(pole(d,p));
        angle.push_back(op.back()?0.:param(d,p).u);
    }
    if (after_one_pole(op)>=0) return 0;
    double sum=0,previous=0,first=0;
    bool started=false;
    for (std::size_t j=0;j<op.size();++j) {
        if (op[j]) continue;
        double u=angle[j];
        if (!started) { first=previous=u; started=true; continue; }
        double w=rotate_at(u,previous);
        sum+=w-previous;
        previous=w;
    }
    if (!started) return 0;
    sum+=rotate_at(first,previous)-previous;
    return sum;
}

P at(const Surface& d,UV q) {
    const P y=local_y(d),er=d.x*dmath::cos(q.u)+y*dmath::sin(q.u);
    switch (d.kind) {
    case Surface::cylinder: return d.o+er*d.r+d.z*q.v;
    case Surface::cone: return d.o+er*(d.r+q.v*dmath::tan(d.angle))+d.z*q.v;
    case Surface::sphere: return d.o+(er*dmath::cos(q.v)+d.z*dmath::sin(q.v))*d.r;
    default: return d.o+er*(d.R+d.r*dmath::cos(q.v))+d.z*(d.r*dmath::sin(q.v));
    }
}
Curve meridian(const Surface& d,P p,P q) {
    if (d.kind==Surface::cylinder || d.kind==Surface::cone) return nurbs::line(p,q);
    const double u=param(d,pole(d,p)?q:p).u;
    const P y=local_y(d),er=d.x*dmath::cos(u)+y*dmath::sin(u);
    const P c=d.kind==Surface::torus?d.o+er*d.R:d.o; // the apex of a spindle torus lies on the axis, with a definite tube angle
    const P n=cross(er,d.z);
    auto height=[&](P a) {
        if (d.kind==Surface::sphere && pole(d,a)) return dot(a-d.o,d.z)>0?pi/2:-pi/2;
        return param(d,a).v;
    };
    return height(p)<height(q)?arc(c,n,p,q):nurbs::times(arc(c,n,q,p));
}
int side_of_edges(const Piece& s) {
    // The directions of the two parameters from their formulas: a difference of two points drowns in the rounding of the coordinates
    // where the radius is small (a fillet shrunk to 1e-9 mm).
    const auto& d=s.d;
    P q=s.loops.front().front()(.5),n;
    const auto uv=param(d,q);
    const double cu=dmath::cos(uv.u),su=dmath::sin(uv.u);
    const P y=local_y(d),er=d.x*cu+y*su;
    double rho=d.r; // the distance to the axis, negative past an apex
    P along=d.z;
    if (d.kind==Surface::cone) { const double t=dmath::tan(d.angle); rho=d.r+uv.v*t; along=d.z+er*t; }
    else if (d.kind!=Surface::cylinder) {
        const double cv=dmath::cos(uv.v);
        rho=(d.kind==Surface::torus?d.R:0)+d.r*cv;
        along=d.z*cv-er*dmath::sin(uv.v);
    }
    d.foot(q,n,q);
    if (!s.sense) n=n*-1.;
    return dot(cross(y*cu-d.x*su,along),n)*rho>0?1:-1;
}
static double golden(const std::function<double(double)>& f,double a,double b) {
    constexpr double gs=0.6180339887498949;
    double x1=b-gs*(b-a),x2=a+gs*(b-a);
    double f1=f(x1),f2=f(x2);
    for (int it=0;it<80 && b-a>1e-15;++it) {
        if (f1<f2) { a=x1; x1=x2; f1=f2; x2=a+gs*(b-a); f2=f(x2); }
        else { b=x2; x2=x1; f2=f1; x1=b-gs*(b-a); f1=f(x1); }
    }
    return std::max(f1,f2);
}
std::vector<double> peaks(const std::function<double(double)>& f,int n) {
    std::vector<double> x,r;
    x.reserve(std::size_t(n)+1);
    for (int i=0;i<=n;++i) x.push_back(f(double(i)/n));
    auto at=[&](int i) { return x[std::size_t(i)]; };
    for (int i=0;i<=n;++i) {
        const int low=std::max(0,i-1),high=std::min(n,i+1),j=std::clamp(i,1,n-1);
        if (!(at(i)>=at(low) && at(i)>=at(high))) continue;
        const bool flat=std::abs(at(j-1)-2*at(j)+at(j+1))<1e-12*(1+std::abs(at(i)));
        r.push_back(flat?at(i):std::max(at(i),golden(f,double(low)/n,double(high)/n)));
    }
    return r;
}
std::vector<double> turns(const Surface& d,const Curve& k,int axis,double ref) {
    int cells=0;
    for (std::size_t j=1;j<k.k.size();++j) cells+=k.k[j]>k.k[j-1];
    const int n=std::max(64,8*cells);
    const bool round=!axis || d.kind==Surface::torus;
    auto value=[&](double t,double from) {
        const P p=k(t);
        if (!axis && pole(d,p)) return from; // no angle of its own there
        const UV q=param(d,p);
        return axis?round?rotate_at(q.v,from):q.v:rotate_at(q.u,from);
    };
    std::vector<double> s,r;
    for (int i=0;i<=n;++i) s.push_back(value(double(i)/n,i?s.back():ref));
    for (int way:{1,-1})
        for (double x:peaks([&](double t) { return way*value(t,s[std::size_t(t*n+.5)]); },n)) r.push_back(way*x);
    return r;
}
std::pair<double,double> reach(const Surface& d,bool sense,const nurbs::Loop& l) {
    constexpr int n=24;
    const auto s=unroll(d,sense,l,0,n);
    double lo=1e300,hi=-1e300;
    for (std::size_t e=0;e<l.size();++e)
        for (double u:turns(d,l[e],0,s[e*n+1].u)) { lo=std::min(lo,u); hi=std::max(hi,u); } // from its first sample past a pole
    return {lo,hi};
}

// Does meridian u of the surface (between heights v0 and v1) lie in or close to a plane to avoid? Three points of the
// meridian within 2 % of the radius of the plane. Only a choice of a free parameter (where the kernel divides a band),
// no decision about the shape: taken amply, so that the seam ends up in general position.
bool meridian_avoided(const Surface& d,double u,double v0,double v1,const Avoid* vm) {
    if (!vm || vm->empty()) return false;
    const P er=d.x*dmath::cos(u)+local_y(d)*dmath::sin(u);
    auto point=[&](double v) {
        switch (d.kind) {
        case Surface::cylinder: return d.o+d.z*v+er*d.r;
        case Surface::cone: return d.o+d.z*v+er*std::max(0.,d.r+v*dmath::tan(d.angle));
        case Surface::sphere: return d.o+d.z*(d.r*dmath::sin(v))+er*(d.r*dmath::cos(v));
        default: return d.o+d.z*(d.r*dmath::sin(v))+er*(d.R+d.r*dmath::cos(v));
        }
    };
    const double bound=.02*(std::abs(d.r)+std::abs(d.R))+1e-9;
    for (auto& [c,n]:*vm) {
        bool in=true;
        for (double v:{v0,(v0+v1)/2,v1}) in=in && std::abs(dot(point(v)-c,n))<=bound;
        if (in) return true;
    }
    return false;
}
// Intersection points of a meridian of a cylinder with the edges of a face, from the surface instead of from the
// evaluated points of every edge separately (those differ by a unit in the last place, and a seam is then not a
// generator). The anchor is a point of the meridian: a vertex of the face that lies on it, otherwise o + er r.
P meridian_anchor(const Piece& s,double u) {
    const auto& d=s.d;
    for (auto& l:s.loops) for (auto& k:l) for (P q:{k.p.front(),k.p.back()})
        if (std::abs(rotate_at(param(d,q).u,u)-u)<=1e-12) return q;
    return d.o+(d.x*dmath::cos(u)+local_y(d)*dmath::sin(u))*d.r;
}
// Is k a circle about the axis of cylinder d (all poles exactly at the same height)?
bool circle_around_axis(const Surface& d,const Curve& k) {
    if (d.kind!=Surface::cylinder || k.g!=2) return false;
    const double h=dot(k.p.front()-d.o,d.z);
    for (P q:k.p) if (dot(q-d.o,d.z)!=h) return false;
    return true;
}
// The intersection of the meridian through the anchor with circle k: the anchor along the axis to the height of k. A
// coordinate that does not change along the axis (component 0 in the axis) is exactly that of the anchor, a coordinate
// in which k is flat (all poles equal) exactly that of k.
P on_meridian(const Surface& d,P anchor,const Curve& k) {
    const double h=dot(k.p.front()-d.o,d.z);
    P p=anchor+d.z*(h-dot(anchor-d.o,d.z));
    double* c[3]={&p.x,&p.y,&p.z};
    const double za[3]={d.z.x,d.z.y,d.z.z},aa[3]={anchor.x,anchor.y,anchor.z};
    for (int i=0;i<3;++i) if (za[i]==0) *c[i]=aa[i];
    auto coord=[](P q,int i) { return i==0?q.x:i==1?q.y:q.z; };
    for (int i=0;i<3;++i) {
        bool equal=true;
        for (P q:k.p) equal=equal && coord(q,i)==coord(k.p.front(),i);
        if (equal) *c[i]=coord(k.p.front(),i);
    }
    return p;
}

// How far a loop turns about the axis and round the tube, and twice the area it bounds in the plane of the parameters (positive: the
// face lies inside it). side: see side_of_edges.
struct Course { double u=0,v=0,area=0; bool over_pole=false; UV low{},high{}; };
static Course course(const Surface& d,const nurbs::Loop& l,int side) {
    std::vector<P> p;
    for (auto& k:l) for (int i=0;i<24;++i) p.push_back(k(i/24.));
    const std::size_t m=p.size();
    std::size_t begin=0;
    while (begin<m && pole(d,p[begin])) ++begin;
    Course c;
    if (begin==m) return c;
    const UV first=param(d,p[begin]);
    UV before=c.low=c.high=first;
    auto go=[&](UV q) {
        c.area+=side*(before.u*q.v-q.u*before.v);
        c.low={std::min(c.low.u,q.u),std::min(c.low.v,q.v)};
        c.high={std::max(c.high.u,q.u),std::max(c.high.v,q.v)};
        before=q;
    };
    for (std::size_t j=1;j<=m;++j) {
        const P here=p[(begin+j)%m];
        if (pole(d,here)) {
            // In the plane of the parameters the pole is a side.
            const double v=d.kind==Surface::torus?rotate_at(param(d,here).v,before.v):param(d,here).v;
            std::size_t next=(begin+j+1)%m;
            while (pole(d,p[next])) next=(next+1)%m;
            const double u=past_pole(side,v>before.v,before.u,param(d,p[next]).u);
            go({before.u,v});
            go({u,v});
            c.over_pole=true;
            continue;
        }
        UV q=param(d,here);
        q.u=rotate_at(q.u,before.u);
        if (d.kind==Surface::torus) q.v=rotate_at(q.v,before.v);
        go(q);
    }
    c.u=before.u-first.u; c.v=before.v-first.v;
    return c;
}

std::vector<Curve> cut_at(const Surface& d,const Curve& k,const std::vector<double>& ts,const std::vector<P>& anchors) {
    std::vector<Curve> r;
    if (ts.size()==2) return {k};
    P c,n;
    const bool around=anchors.size()+2==ts.size() && circle_around_axis(d,k) && circular_arc(k,c,n);
    if (around) c=d.o+d.z*dot(k.p.front()-d.o,d.z);
    for (std::size_t i=1;i<ts.size();++i) {
        const bool first=i==1,last=i+1==ts.size();
        Curve piece=around?piece_of(k,first,last,arc(c,n,first?k.p.front():r.back().p.back(),last?k.p.back():on_meridian(d,anchors[i-1],k)))
                          :sub_edge(k,ts[i-1],ts[i]);
        if (!first) piece.p.front()=r.back().p.back();
        r.push_back(std::move(piece));
    }
    return r;
}

bool goes_all_round(const Piece& s) {
    const auto& d=s.d;
    const bool ring=d.kind==Surface::torus && d.R>d.r;
    const int side=side_of_edges(s);
    bool band=false;
    for (auto& l:s.loops) {
        const Course c=course(d,l,side);
        if (ring && (std::abs(c.v)>pi || c.high.v-c.low.v>=2*pi)) return true;
        if (c.over_pole?std::abs(c.u)>pi:std::abs(c.u)<=pi && c.high.u-c.low.u>=2*pi) return true;
        band=band || std::abs(c.u)>pi || c.area>0;
    }
    return !band && (d.kind==Surface::torus || d.kind==Surface::sphere);
}
std::optional<double> tube_middle(const Piece& s) {
    const int side=side_of_edges(s);
    for (auto& l:s.loops) {
        const Course c=course(s.d,l,side);
        if (std::abs(c.u)>pi || std::abs(c.v)>pi || !(c.area>0)) continue;
        const double mid=(c.low.v+c.high.v)/2,turns=2*pi*std::round((mid-s.d.v0)/(2*pi));
        if (c.low.v-turns<=s.d.v0-pi || c.high.v-turns>=s.d.v0+pi) return mid;
    }
    return std::nullopt;
}

std::vector<Piece> by_outer_loop(const Surface& d,bool sense,const std::vector<nurbs::Loop>& loops,double mid,int side) {
    std::vector<std::vector<UV>> shape;
    std::vector<double> area;
    for (auto& l:loops) {
        auto& r=shape.emplace_back();
        for (auto& k:l) for (int i=0;i<16;++i) { auto q=param(d,k(i/16.)); q.u=rotate_at(q.u,mid); r.push_back(q); }
        double a=0;
        for (std::size_t i=0;i<r.size();++i) { auto& p=r[i]; auto& q=r[(i+1)%r.size()]; a+=p.u*q.v-q.u*p.v; }
        area.push_back(a/2*side);
    }
    auto inner=[](const std::vector<UV>& r,UV q) {
        bool in=false;
        for (std::size_t i=0,j=r.size()-1;i<r.size();j=i++)
            if ((r[i].v>q.v)!=(r[j].v>q.v) && q.u<(r[j].u-r[i].u)*(q.v-r[i].v)/(r[j].v-r[i].v)+r[i].u) in=!in;
        return in;
    };
    std::vector<Piece> faces;
    std::vector<int> face(loops.size(),-1); // per outer loop its face
    for (std::size_t i=0;i<loops.size();++i) if (area[i]>0) { face[i]=int(faces.size()); faces.push_back(Piece{d,sense,{loops[i]}}); }
    for (std::size_t i=0;i<loops.size();++i) {
        if (face[i]>=0) continue;
        auto q=param(d,loops[i].front()(.5)); q.u=rotate_at(q.u,mid);
        int around=-1; // the smallest outer loop around it
        for (std::size_t b=0;b<loops.size();++b)
            if (face[b]>=0 && (around<0 || area[b]<area[std::size_t(around)]) && inner(shape[b],q)) around=int(b);
        require(around>=0,"an opening in a round face lies outside the edges that bound the face");
        faces[std::size_t(face[std::size_t(around)])].loops.push_back(loops[i]);
    }
    return faces;
}
}
