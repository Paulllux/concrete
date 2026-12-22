// A planar profile swept along an unbounded screw motion about the z axis, together with revolved profiles and right
// prisms along that axis.
//
// In every half-plane through the axis (radius rho, height z) the section is a boolean combination of polygons: the
// fixed revolved profiles, the copies of the swept profile that shift upward with the angle phi (pitch*phi/2pi) and
// the rays through a prism. Every edge lies on a line nr*rho + nz*z = d(phi) with a fixed normal. Between two events,
// where three lines pass through one point, the combinatorics of the section stay the same and every vertex follows
// from two fixed lines. Every edge then sweeps a strip over the angle interval: a piece of cylinder, cone or plane, or
// a piece of helicoid (spline). Fixed horizontal edges that exist at every angle become one face; the edges between
// two such faces form a chain with its own events.
#include "sweep/sweep_body.h"
#include <algorithm>
#include <map>
#include "core/libm.h"
#include "core/instr.h"

namespace wkern::body_sweep {
namespace {
constexpr double TWO_PI=2*PI;

struct Line {
    double nr=0,nz=0,d0=0,d1=0;
    bool prism=false;
    double pd=0,pa=0,ha=0,hb=0; // prism: angles of the end points of the side
    double d(double f) const {return prism?pd/dmath::cos(f-pa):d0+d1*f;}
};
struct Point {double r,z;};
struct Seg {Point a,b; int line;};
using Polygon=std::vector<Seg>;
struct Cell {double a,b; int la,lb;};
using Cells=std::vector<Cell>;

Cells fuse(Cells a,const Cells& b,double eps) {
    a.insert(a.end(),b.begin(),b.end());
    std::stable_sort(a.begin(),a.end(),[](const Cell& x,const Cell& y){return x.a<y.a;});
    Cells r;
    for(auto& v:a) {
        if(!r.empty() && v.a<=r.back().b+eps) {
            if(v.b>r.back().b+eps) {r.back().b=v.b;r.back().lb=v.lb;}
        } else r.push_back(v);
    }
    return r;
}
Cells section(const Cells& a,const Cells& b,double eps) {
    Cells r;
    for(auto& x:a) for(auto& y:b) {
        Cell v=x;
        if(y.a>v.a+eps) {v.a=y.a;v.la=y.la;}
        if(y.b<v.b-eps) {v.b=y.b;v.lb=y.lb;}
        if(v.b>v.a+eps) r.push_back(v);
    }
    std::stable_sort(r.begin(),r.end(),[](const Cell& x,const Cell& y){return x.a<y.a;});
    return r;
}
Cells difference(const Cells& a,const Cells& b,double eps) {
    Cells r;
    for(auto& x:a) {
        Cells rest{x};
        for(auto& y:b) {
            Cells created;
            for(auto& v:rest) {
                if(y.b<=v.a+eps || y.a>=v.b-eps) {created.push_back(v);continue;}
                if(y.a>v.a+eps) created.push_back({v.a,y.a,v.la,y.la});
                if(y.b<v.b-eps) created.push_back({y.b,v.b,y.lb,v.lb});
            }
            rest=std::move(created);
        }
        r.insert(r.end(),rest.begin(),rest.end());
    }
    std::stable_sort(r.begin(),r.end(),[](const Cell& x,const Cell& y){return x.a<y.a;});
    return r;
}

struct Node {
    int op=0; // 0 leaf, 1 union, 2 difference, 3 intersection
    int sheet=-1;
    std::vector<Node> k;
};
struct Sheet {
    int kind=0; // 0 revolution, 1 swept profile, 2 prism
    std::vector<Point> p;
    std::vector<int> line;
    std::vector<std::vector<int>> copy;
    int kmin=0;
    double z0=0,z1=0;
    int lower=-1,upper=-1;
};
// A chain between two fixed end edges, with its lines in loop order.
struct Build {
    int before=-1,after=-1;
    std::vector<int> l;
    bool operator==(const Build& b) const {return before==b.before && after==b.after && l==b.l;}
};
struct Interval {double a,b; Build k;};

struct Thread {
    std::vector<Line> lines;
    std::vector<Sheet> sheets;
    Node tree;
    double pitch=0,scale=1,eps=1e-10;
    double zlo=1e300,zhi=-1e300,rmax=0;
    int axis=-1;
    std::vector<double> fixed_angles;

    int line(Line l) {
        double n=dmath::hypot(l.nr,l.nz);
        if(!(n>0)) refuse("thread: edge without length");
        l.nr/=n;l.nz/=n;l.d0/=n;l.d1/=n;
        if(l.nr<0 || (l.nr==0 && l.nz<0)) {l.nr=-l.nr;l.nz=-l.nz;l.d0=-l.d0;l.d1=-l.d1;}
        if(instr::abs(l.nr)<1e-15) l.nr=0;
        if(instr::abs(l.nz)<1e-15) l.nz=0;
        for(size_t i=0;i<lines.size();++i) {
            auto& m=lines[i];
            if(m.prism || instr::abs(m.nr-l.nr)>1e-12 || instr::abs(m.nz-l.nz)>1e-12) continue;
            if(instr::abs(m.d0-l.d0)<=1e-12*scale && instr::abs(m.d1-l.d1)<=1e-12*scale) return int(i);
        }
        lines.push_back(l);
        return int(lines.size())-1;
    }
    int edge(Point p,Point q,double d1=0) {
        if(dmath::hypot(q.r-p.r,q.z-p.z)<=1e-12*scale) refuse("thread: edge without length");
        Line l;
        l.nr=q.z-p.z;l.nz=p.r-q.r;
        l.d0=l.nr*p.r+l.nz*p.z;
        l.d1=l.nz*d1;
        return line(l);
    }
    Point cut(int a,int b,double f) const {
        auto& p=lines[a];auto& q=lines[b];
        double det=p.nr*q.nz-p.nz*q.nr;
        if(instr::abs(det)<1e-12) refuse("thread: parallel neighboring edges");
        double x=p.d(f),y=q.d(f);
        return {(x*q.nz-y*p.nz)/det,(p.nr*y-q.nr*x)/det};
    }
    double radius(int l,double z,double f) const {
        auto& m=lines[l];
        return (m.d(f)-m.nz*z)/m.nr;
    }

    // ------------------------------------------------------------ recipe
    std::vector<Point> points(const Json& j) {
        std::vector<Point> p;
        if(j.kind!=Json::list || j.size()<3) refuse("thread: polygon of at least three points expected");
        for(auto& q:j.a) {
            if(q.kind!=Json::list || q.size()!=2) refuse("thread: point (radius, height) expected");
            p.push_back({q[0].num(),q[1].num()});
        }
        return p;
    }
    Node read(const Json& j) {
        if(j.kind!=Json::list || j.size()<2 || j[0].kind!=Json::text) refuse("thread: invalid subshape");
        const auto& s=j[0].s;
        Node k;
        if(s=="union" || s=="difference" || s=="intersection") {
            k.op=s=="union"?1:s=="difference"?2:3;
            for(size_t i=1;i<j.size();++i) k.k.push_back(read(j[i]));
            if(k.k.size()<2) refuse("thread: operation with at least two parts");
            return k;
        }
        Sheet b;
        if(s=="turned") {
            b.kind=0;
            b.p=points(j[1]);
            for(auto& q:b.p) {
                if(q.r<0) refuse("thread: revolved profile beyond the axis");
                rmax=std::max(rmax,q.r);zlo=std::min(zlo,q.z);zhi=std::max(zhi,q.z);
            }
        } else if(s=="prism") {
            if(j.size()!=4) refuse("thread: prism with base face, bottom and top expected");
            b.kind=2;
            b.p=points(j[1]);
            b.z0=j[2].num();b.z1=j[3].num();
            if(!(b.z1>b.z0)) refuse("thread: prism without height");
            for(auto& q:b.p) rmax=std::max(rmax,dmath::hypot(q.r,q.z));
            zlo=std::min(zlo,b.z0);zhi=std::max(zhi,b.z1);
        } else refuse("thread: unknown subshape "+s);
        sheets.push_back(b);
        k.sheet=int(sheets.size())-1;
        return k;
    }
    void lines_make(const std::vector<Point>& profile) {
        scale=dmath::hypot(rmax,zhi-zlo);
        eps=1e-10*scale;
        axis=line({1,0,0,0});
        for(auto& b:sheets) {
            const size_t n=b.p.size();
            if(b.kind==0) for(size_t i=0;i<n;++i) b.line.push_back(edge(b.p[i],b.p[(i+1)%n]));
            if(b.kind==2) {
                // Every side lies on m.x=pd with pd>0. In the half-plane a vertical line at radius pd/cos(phi-pa).
                for(size_t i=0;i<n;++i) {
                    Point p=b.p[i],q=b.p[(i+1)%n];
                    double mx=q.z-p.z,my=p.r-q.r,l=dmath::hypot(mx,my);
                    if(!(l>1e-12*scale)) refuse("thread: prism side without length");
                    mx/=l;my/=l;
                    double pd=mx*p.r+my*p.z;
                    if(pd<0) {pd=-pd;mx=-mx;my=-my;}
                    if(pd<=1e-9*scale) refuse("thread: prism side through the axis");
                    Line m;
                    m.nr=1;m.prism=true;m.pd=pd;m.pa=dmath::atan2(my,mx);
                    m.ha=dmath::atan2(p.z,p.r);m.hb=dmath::atan2(q.z,q.r);
                    lines.push_back(m);
                    b.line.push_back(int(lines.size())-1);
                    double h=dmath::atan2(p.z,p.r);
                    fixed_angles.push_back(h<0?h+TWO_PI:h);
                }
                b.lower=line({0,1,b.z0,0});
                b.upper=line({0,1,b.z1,0});
            }
        }
        // Copies of the profile that can touch the fixed shapes at an angle in [0,2pi], at distance |pitch| from each
        // other; they shift by pitch*phi/2pi (left-handed: downward).
        double lo=1e300,hi=-1e300;
        for(auto& q:profile) {
            if(q.r<0) refuse("thread: profile beyond the axis");
            lo=std::min(lo,q.z);hi=std::max(hi,q.z);
        }
        const double P=instr::abs(pitch);
        Sheet b;
        b.kind=1;
        b.p=profile;
        b.kmin=int(std::floor((zlo-hi)/P))-2;
        int kmax=int(std::ceil((zhi-lo)/P))+2;
        if(kmax-b.kmin>4000) refuse("thread: too many turns");
        for(int k=b.kmin;k<=kmax;++k) {
            std::vector<int> l;
            for(size_t i=0;i<profile.size();++i) {
                Point p=profile[i],q=profile[(i+1)%profile.size()];
                p.z+=P*k;q.z+=P*k;
                l.push_back(edge(p,q,pitch/TWO_PI));
            }
            b.copy.push_back(l);
        }
        sheets.push_back(b);
    }

    // ------------------------------------------------------------ half-plane
    std::vector<std::vector<Polygon>> segments(double f) const {
        std::vector<std::vector<Polygon>> out(sheets.size());
        for(size_t ib=0;ib<sheets.size();++ib) {
            auto& b=sheets[ib];
            const size_t n=b.p.size();
            if(b.kind==0) {
                Polygon v;
                for(size_t i=0;i<n;++i) v.push_back({b.p[i],b.p[(i+1)%n],b.line[i]});
                out[ib].push_back(v);
            } else if(b.kind==1) {
                const double s=pitch*f/TWO_PI;
                for(size_t k=0;k<b.copy.size();++k) {
                    const double h=instr::abs(pitch)*(b.kmin+int(k))+s;
                    Polygon v;
                    for(size_t i=0;i<n;++i) {
                        Point p=b.p[i],q=b.p[(i+1)%n];
                        v.push_back({{p.r,p.z+h},{q.r,q.z+h},b.copy[k][i]});
                    }
                    out[ib].push_back(v);
                }
            } else {
                const double cx=dmath::cos(f),cy=dmath::sin(f);
                std::vector<std::pair<double,int>> t;
                int inner=0;
                for(size_t i=0;i<n;++i) {
                    Point p=b.p[i],q=b.p[(i+1)%n];
                    if((p.z>0)!=(q.z>0) && p.r+(0-p.z)*(q.r-p.r)/(q.z-p.z)>0) inner^=1;
                    double ex=q.r-p.r,ey=q.z-p.z,nm=cx*ey-cy*ex;
                    if(instr::abs(nm)<1e-14*dmath::hypot(ex,ey)) continue;
                    double s=-(cx*p.z-cy*p.r)/nm,tt=(p.r*ey-p.z*ex)/nm;
                    if(s>=0 && s<1 && tt>0) t.push_back({tt,b.line[i]});
                }
                std::stable_sort(t.begin(),t.end());
                if(inner) t.insert(t.begin(),{0.,axis});
                for(size_t i=0;i+1<t.size();i+=2) {
                    double a=t[i].first,c=t[i+1].first;
                    out[ib].push_back({{{a,b.z0},{c,b.z0},b.lower},{{c,b.z0},{c,b.z1},t[i+1].second},
                                       {{c,b.z1},{a,b.z1},b.upper},{{a,b.z1},{a,b.z0},t[i].second}});
                }
            }
        }
        return out;
    }
    Cells eval(const Node& k,const std::vector<Cells>& b) const {
        if(!k.op) return b[k.sheet];
        Cells r=eval(k.k[0],b);
        for(size_t i=1;i<k.k.size();++i) {
            auto v=eval(k.k[i],b);
            r=k.op==1?fuse(r,v,eps):k.op==2?difference(r,v,eps):section(r,v,eps);
        }
        return r;
    }

    // The loops of the section at angle f, as a row of lines counter-clockwise (the solid left of every edge).
    std::vector<std::vector<int>> slice(double f) const {
        auto segs=segments(f);
        std::vector<double> zs;
        std::vector<const Seg*> slanted;
        for(auto& b:segs) for(auto& v:b) for(auto& s:v) {
            zs.push_back(s.a.z);zs.push_back(s.b.z);
            if(s.a.z!=s.b.z) slanted.push_back(&s);
        }
        for(size_t i=0;i<slanted.size();++i) for(size_t j=i+1;j<slanted.size();++j) {
            auto& s=*slanted[i];auto& t=*slanted[j];
            if(s.line==t.line) continue;
            auto& p=lines[s.line];auto& q=lines[t.line];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(instr::abs(det)<1e-12) continue;
            double z=(p.nr*q.d(f)-q.nr*p.d(f))/det;
            double lo=std::max(std::min(s.a.z,s.b.z),std::min(t.a.z,t.b.z));
            double hi=std::min(std::max(s.a.z,s.b.z),std::max(t.a.z,t.b.z));
            if(z>lo && z<hi) zs.push_back(z);
        }
        std::stable_sort(zs.begin(),zs.end());
        std::vector<double> z;
        for(double x:zs) if(z.empty() || x>z.back()+eps) z.push_back(x);
        struct Layer {double z0,z1; Cells v;};
        std::vector<Layer> layers;
        for(size_t i=0;i+1<z.size();++i) {
            const double zm=(z[i]+z[i+1])/2;
            std::vector<Cells> sheet(sheets.size());
            for(size_t ib=0;ib<sheets.size();++ib) for(auto& v:segs[ib]) {
                std::vector<std::pair<double,int>> x;
                for(auto& s:v) if(std::min(s.a.z,s.b.z)<zm && zm<std::max(s.a.z,s.b.z))
                    x.push_back({radius(s.line,zm,f),s.line});
                if(x.size()%2) refuse("thread: open section");
                std::stable_sort(x.begin(),x.end());
                Cells w;
                for(size_t k=0;k<x.size();k+=2)
                    if(x[k+1].first>x[k].first+eps) w.push_back({x[k].first,x[k+1].first,x[k].second,x[k+1].second});
                sheet[ib]=fuse(sheet[ib],w,eps);
            }
            layers.push_back({z[i],z[i+1],eval(tree,sheet)});
        }
        if(!layers.empty() && (!layers.front().v.empty() || !layers.back().v.empty()))
            refuse("thread: swept profile not bounded by the fixed shapes");
        struct LocalEdge {Point a,b; int line;};
        std::vector<LocalEdge> edges;
        auto op=[&](int l,double h){return Point{radius(l,h,f),h};};
        for(auto& L:layers) for(auto& v:L.v) {
            edges.push_back({op(v.lb,L.z0),op(v.lb,L.z1),v.lb});
            edges.push_back({op(v.la,L.z1),op(v.la,L.z0),v.la});
        }
        auto horizontal=[&](double h,double r) {
            for(auto& b:segs) for(auto& v:b) for(auto& s:v)
                if(s.a.z==s.b.z && instr::abs(s.a.z-h)<=eps &&
                   r>std::min(s.a.r,s.b.r)-eps && r<std::max(s.a.r,s.b.r)+eps) return s.line;
            refuse("thread: horizontal edge without a surface");
        };
        for(size_t i=0;i<=layers.size();++i) {
            double h=i<layers.size()?layers[i].z0:layers.back().z1;
            Cells lower,upper;
            if(i>0) for(auto& v:layers[i-1].v) lower.push_back({op(v.la,h).r,op(v.lb,h).r,v.la,v.lb});
            if(i<layers.size()) for(auto& v:layers[i].v) upper.push_back({op(v.la,h).r,op(v.lb,h).r,v.la,v.lb});
            for(auto& v:difference(upper,lower,eps)) edges.push_back({{v.a,h},{v.b,h},horizontal(h,(v.a+v.b)/2)});
            for(auto& v:difference(lower,upper,eps)) edges.push_back({{v.b,h},{v.a,h},horizontal(h,(v.a+v.b)/2)});
        }
        // Link the edges into loops.
        std::vector<int> order(edges.size());
        for(size_t i=0;i<edges.size();++i) order[i]=int(i);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return edges[a].a.z<edges[b].a.z;});
        std::vector<double> key;
        for(int i:order) key.push_back(edges[i].a.z);
        const double tol=10*eps;
        std::vector<char> used(edges.size(),0);
        std::vector<std::vector<int>> loops;
        for(size_t s=0;s<edges.size();++s) {
            if(used[s]) continue;
            std::vector<int> loop;
            size_t i=s;
            while(true) {
                used[i]=1;
                loop.push_back(edges[i].line);
                Point e=edges[i].b;
                if(dmath::hypot(e.r-edges[s].a.r,e.z-edges[s].a.z)<=tol && loop.size()>1) {
                    // Close only if no other free edge starts here.
                    bool other=false;
                    for(auto it=std::lower_bound(key.begin(),key.end(),e.z-tol);
                        it!=key.end() && *it<=e.z+tol;++it) {
                        int j=order[it-key.begin()];
                        if(!used[j] && instr::abs(edges[j].a.r-e.r)<=tol) other=true;
                    }
                    if(other) refuse("thread: section touches itself at a point");
                    break;
                }
                int next=-1,count=0;
                for(auto it=std::lower_bound(key.begin(),key.end(),e.z-tol);
                    it!=key.end() && *it<=e.z+tol;++it) {
                    int j=order[it-key.begin()];
                    if(!used[j] && instr::abs(edges[j].a.r-e.r)<=tol) {next=j;++count;}
                }
                if(count!=1) refuse(count?"thread: section touches itself at a point":"thread: open loop in the section");
                i=size_t(next);
            }
            // Join consecutive pieces on the same line.
            std::vector<int> l;
            for(int x:loop) if(l.empty() || l.back()!=x) l.push_back(x);
            while(l.size()>1 && l.front()==l.back()) l.pop_back();
            if(l.size()<3) refuse("thread: degenerate loop");
            loops.push_back(l);
        }
        return loops;
    }

    // ------------------------------------------------------------ events
    bool on_segment(int l,Point p,const std::vector<std::vector<Polygon>>& segs) const {
        for(auto& b:segs) for(auto& v:b) for(auto& s:v) {
            if(s.line!=l) continue;
            double dr=s.b.r-s.a.r,dz=s.b.z-s.a.z,ll=dr*dr+dz*dz;
            double t=((p.r-s.a.r)*dr+(p.z-s.a.z)*dz)/ll;
            if(t>-1e-9 && t<1+1e-9) return true;
        }
        return false;
    }
    std::vector<double> events() const {
        std::vector<double> h{0,TWO_PI};
        for(double x:fixed_angles) h.push_back(x);
        std::vector<int> affine;
        for(size_t i=0;i<lines.size();++i) if(!lines[i].prism) affine.push_back(int(i));
        const double s=instr::abs(pitch)/TWO_PI;
        for(size_t a=0;a<affine.size();++a) for(size_t b=a+1;b<affine.size();++b) {
            auto& p=lines[affine[a]];auto& q=lines[affine[b]];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(instr::abs(det)<1e-12) continue;
            for(size_t c=b+1;c<affine.size();++c) {
                auto& r=lines[affine[c]];
                auto three=[&](double x,double y,double z) {
                    return x*(q.nr*r.nz-q.nz*r.nr)-y*(p.nr*r.nz-p.nz*r.nr)+z*det;
                };
                double v0=three(p.d0,q.d0,r.d0),v1=three(p.d1,q.d1,r.d1);
                if(instr::abs(v1)<=1e-12*s) continue;
                double f=-v0/v1;
                if(!(f>1e-12 && f<TWO_PI-1e-12)) continue;
                Point x=cut(affine[a],affine[b],f);
                if(x.r<-eps || x.r>rmax+eps || x.z<zlo-eps || x.z>zhi+eps) continue;
                auto segs=segments(f);
                if(on_segment(affine[a],x,segs) && on_segment(affine[b],x,segs) && on_segment(affine[c],x,segs))
                    h.push_back(f);
            }
        }
        // A prism side passing a vertex at a fixed radius, inside its own angle range.
        struct Vertex {int a,b; double r;};
        std::vector<Vertex> fixed;
        for(size_t a=0;a<affine.size();++a) for(size_t b=a+1;b<affine.size();++b) {
            auto& p=lines[affine[a]];auto& q=lines[affine[b]];
            double det=p.nr*q.nz-p.nz*q.nr;
            if(instr::abs(det)<1e-12 || instr::abs(p.d1*q.nz-q.d1*p.nz)>1e-12*s) continue;
            fixed.push_back({affine[a],affine[b],cut(affine[a],affine[b],0).r});
        }
        auto round=[](double x){x=std::fmod(x,TWO_PI);return x<0?x+TWO_PI:x;};
        for(size_t im=0;im<lines.size();++im) {
            auto& m=lines[im];
            if(!m.prism) continue;
            double begin=m.ha,span=round(m.hb-m.ha);
            if(span>PI) {begin=m.hb;span=TWO_PI-span;}
            for(auto& v:fixed) {
                if(!(v.r>m.pd)) continue;
                double w=dmath::acos(m.pd/v.r);
                for(double f:{round(m.pa-w),round(m.pa+w)}) {
                    if(round(f-begin)>span+1e-12) continue;
                    auto segs=segments(f);
                    Point x=cut(v.a,v.b,f);
                    if(on_segment(v.a,x,segs) && on_segment(v.b,x,segs) && x.z>=zlo-eps && x.z<=zhi+eps)
                        h.push_back(f);
                }
            }
        }
        std::stable_sort(h.begin(),h.end());
        std::vector<double> u;
        for(double x:h) if(u.empty() || x>u.back()+1e-9) u.push_back(x);
        if(u.back()<TWO_PI) u.back()=TWO_PI;
        return u;
    }
};

Surface surface_of(const Line& l,double z) {
    if(l.prism || (l.nr==0 && l.d1==0)) return flat();
    if(l.d1!=0) return {};
    if(l.nz==0) return cylinder({0,0,0},{0,0,1},l.d0);
    return cone({0,0,z},{0,0,1},(l.d0-l.nz*z)/l.nr,dmath::atan(-l.nz/l.nr));
}
}

void wire_sweep(Shell& s,const Json& o) {
    Thread d;
    auto g=o.field("tool"),bw=o.field("motion"),w=o.field("workpiece"),op=o.field("operation");
    if(!is_kind(*g,"profile") || g->size()!=2) refuse("thread: tool [\"profile\", points] expected");
    if(!bw || !is_kind(*bw,"screw") || bw->size()!=2) refuse("thread: screw motion expected");
    auto& b=(*bw)[1];
    auto axis=b.field("axis"),sp=b.field("pitch");
    if(!axis || !sp) refuse("thread: axis and pitch expected");
    if(b.field("from") || b.field("to")) refuse("thread: a profile sweeps here only along an unbounded screw");
    V3 o0=(*axis)[0].v3(),o1=(*axis)[1].v3();
    if(norm(o0)!=0 || o1[0]!=0 || o1[1]!=0 || !(o1[2]>0)) refuse("thread: screw axis is not the z axis");
    d.pitch=sp->num();
    if(d.pitch==0) refuse("thread: pitch zero");
    if(!w || !op) refuse("thread: workpiece and operation expected");
    auto profile=d.points((*g)[1]);
    Node work=d.read(*w),sweep;
    std::vector<std::pair<int,Node>> afterwards;
    Node window;
    bool with_window=false;
    if(auto v=o.field("window")) {window=d.read(*v);with_window=true;}
    if(auto n=o.field("then")) for(auto& x:n->a) {
        if(x.kind!=Json::list || x.size()!=2 || x[0].kind!=Json::text) refuse("thread: [operation, shape] expected");
        int k=x[0].s=="union"?1:x[0].s=="difference"?2:x[0].s=="intersection"?3:0;
        if(!k) refuse("thread: unknown operation "+x[0].s);
        afterwards.push_back({k,d.read(x[1])});
    }
    if(d.sheets.empty() || d.rmax<=0) refuse("thread: no fixed shape");
    d.lines_make(profile);
    sweep.sheet=int(d.sheets.size())-1;
    if(with_window) {Node k;k.op=3;k.k={sweep,window};sweep=k;}
    int feat=op->s=="union"?1:op->s=="difference"?2:op->s=="intersection"?3:0;
    if(!feat) refuse("thread: unknown operation "+op->s);
    d.tree.op=feat;
    d.tree.k={work,sweep};
    for(auto& [k,v]:afterwards) {Node n;n.op=k;n.k={d.tree,v};d.tree=n;}

    // Sections between the events.
    auto h=d.events();
    struct Part {double a,b; std::vector<std::vector<int>> loops;};
    std::vector<Part> parts;
    // A prism side does not follow the angle affinely. Its meetings with moving vertices are not determined
    // beforehand: check there that the section stays the same over the whole interval.
    auto canon=[](std::vector<std::vector<int>> l) {
        for(auto& x:l) {
            auto best=x;
            for(size_t i=1;i<x.size();++i) {
                std::vector<int> y(x.begin()+i,x.end());
                y.insert(y.end(),x.begin(),x.begin()+i);
                if(y<best) best=y;
            }
            x=best;
        }
        std::stable_sort(l.begin(),l.end());
        return l;
    };
    for(size_t i=0;i+1<h.size();++i) {
        parts.push_back({h[i],h[i+1],d.slice((h[i]+h[i+1])/2)});
        bool prism=false;
        for(auto& l:parts.back().loops) for(int k:l) prism|=d.lines[k].prism;
        if(!prism) continue;
        auto ref=canon(parts.back().loops);
        for(double t:{.125,.375,.625,.875})
            if(canon(d.slice(h[i]+t*(h[i+1]-h[i])))!=ref)
                refuse("thread: prism side meets a moving vertex (event not determined)");
    }
    // Fixed end edges: horizontal, motionless and present at every angle.
    std::map<int,int> counter;
    for(auto& x:parts) {
        std::map<int,int> here;
        for(auto& l:x.loops) for(int k:l) ++here[k];
        for(auto [k,n]:here) {
            auto& m=d.lines[k];
            if(k==d.axis || (!m.prism && m.nr==0 && m.d1==0)) {
                if(n!=1) counter[k]=-1000000;
                else ++counter[k];
            }
        }
    }
    std::vector<char> end(d.lines.size(),0);
    for(auto [k,n]:counter) if(n==int(parts.size())) end[k]=1;
    // Chains per part.
    std::map<std::pair<int,int>,std::vector<Interval>> chains;
    for(auto& x:parts) {
        for(auto& l:x.loops) {
            std::vector<size_t> e;
            for(size_t i=0;i<l.size();++i) if(end[l[i]]) e.push_back(i);
            if(e.empty()) refuse("thread: loop without a fixed end face");
            for(size_t j=0;j<e.size();++j) {
                Build k;
                k.before=l[e[j]];
                k.after=l[e[(j+1)%e.size()]];
                for(size_t i=(e[j]+1)%l.size();i!=e[(j+1)%e.size()];i=(i+1)%l.size()) k.l.push_back(l[i]);
                auto& row=chains[{k.before,k.after}];
                if(!row.empty() && row.back().b==x.a && row.back().k==k) row.back().b=x.b;
                else row.push_back({x.a,x.b,k});
            }
        }
    }
    for(auto& [sl,row]:chains) {
        if(row.front().a!=0 || row.back().b!=TWO_PI) refuse("thread: changing loops in the section");
        for(size_t i=1;i<row.size();++i) if(row[i].a!=row[i-1].b) refuse("thread: changing loops in the section");
        // No full circle as one edge.
        std::vector<Interval> fine;
        for(auto& x:row) {
            int n=std::max(1,int(std::ceil((x.b-x.a)/(PI/2)-1e-12)));
            for(int i=0;i<n;++i) fine.push_back({x.a+(x.b-x.a)*i/n,i+1==n?x.b:x.a+(x.b-x.a)*(i+1)/n,x.k});
        }
        row=fine;
    }
    auto vertices=[&](const Build& k,double f) {
        std::vector<int> l{k.before};
        l.insert(l.end(),k.l.begin(),k.l.end());
        l.push_back(k.after);
        std::vector<Point> p;
        for(size_t i=0;i+1<l.size();++i) p.push_back(d.cut(l[i],l[i+1],f));
        return p;
    };
    const double tol=1e-9*d.scale;
    // Strips.
    for(auto& [sl,row]:chains) {
        const size_t n=row.size();
        for(size_t j=0;j<n;++j) {
            auto& x=row[j];
            if(x.k.l.empty()) continue;
            auto& prior=row[(j+n-1)%n];
            auto& following=row[(j+1)%n];
            auto here_a=vertices(x.k,x.a),here_b=vertices(x.k,x.b);
            auto other_a=vertices(prior.k,j?x.a:TWO_PI),other_b=vertices(following.k,j+1<n?x.b:0.);
            other_a.insert(other_a.end(),here_a.begin(),here_a.end());
            other_b.insert(other_b.end(),here_b.begin(),here_b.end());
            std::vector<int> l{x.k.before};
            l.insert(l.end(),x.k.l.begin(),x.k.l.end());
            l.push_back(x.k.after);
            for(size_t i=1;i+1<l.size();++i) {
                auto split=[&](const std::vector<Point>& p,const std::vector<Point>& q) {
                    Point A=p[i-1],B=p[i];
                    double dr=B.r-A.r,dz=B.z-A.z,L=dmath::hypot(dr,dz);
                    std::vector<double> u{0};
                    if(L>tol) for(auto c:q) {
                        double t=((c.r-A.r)*dr+(c.z-A.z)*dz)/(L*L);
                        double e=dmath::hypot(c.r-A.r-t*dr,c.z-A.z-t*dz);
                        if(e<tol && t*L>tol && (1-t)*L>tol) u.push_back(t);
                    }
                    std::stable_sort(u.begin()+1,u.end());
                    std::vector<double> v{0};
                    for(size_t k=1;k<u.size();++k) if((u[k]-v.back())*L>tol) v.push_back(u[k]);
                    v.push_back(1);
                    return v;
                };
                auto bu=split(here_a,other_a),tu=split(here_b,other_b);
                const Line L0=d.lines[l[i-1]],L1=d.lines[l[i]],L2=d.lines[l[i+1]];
                const double fa=x.a,fb=x.b;
                auto cut=[](const Line& p,const Line& q,double f) {
                    double det=p.nr*q.nz-p.nz*q.nr,u=p.d(f),v=q.d(f);
                    return Point{(u*q.nz-v*p.nz)/det,(p.nr*v-q.nr*u)/det};
                };
                Field f=[=](double u,double v) {
                    double ph=fa+(fb-fa)*v;
                    Point A=cut(L0,L1,ph),B=cut(L1,L2,ph);
                    double r=A.r+u*(B.r-A.r),z=A.z+u*(B.z-A.z);
                    const auto h=dmath::sincos(ph);
                    return V3{r*h.c,r*h.s,z};
                };
                Point m=d.cut(l[i-1],l[i],(fa+fb)/2),m2=d.cut(l[i],l[i+1],(fa+fb)/2);
                Surface dr=surface_of(L1,(m.z+m2.z)/2);
                // Rungs from the bottom edge to the top edge without T-junctions.
                size_t a=0,c=0;
                while(a+1<bu.size() || c+1<tu.size()) {
                    size_t a2=a,c2=c;
                    if(a+1==bu.size()) ++c2;
                    else if(c+1==tu.size()) ++a2;
                    else if(instr::abs(bu[a+1]-tu[c+1])<1e-12) {++a2;++c2;}
                    else if(bu[a+1]<tu[c+1]) ++a2;
                    else ++c2;
                    const double b0=bu[a],b1=bu[a2],t0=tu[c],t1=tu[c2];
                    s.piece([=](double p,double q) {
                        double lo=b0+p*(b1-b0),hi=t0+p*(t1-t0);
                        return f(lo+q*(hi-lo),q);
                    },dr,true);
                    a=a2;c=c2;
                }
            }
        }
    }
    // End faces.
    for(size_t c=0;c<d.lines.size();++c) {
        if(!end[c] || int(c)==d.axis) continue;
        const std::vector<Interval>* before=nullptr;
        const std::vector<Interval>* after=nullptr;
        for(auto& [sl,row]:chains) {
            if(sl.second==int(c)) before=&row;
            if(sl.first==int(c)) after=&row;
        }
        if(!before || !after) refuse("thread: end face without neighbors");
        // The vertex at the end of the chain before it and at the start of the one after it.
        auto trace=[&](const std::vector<Interval>& row,bool last,bool rising) {
            Loop l;
            std::vector<Curve> k;
            for(auto& x:row) {
                size_t idx=last?x.k.l.size():0;
                std::vector<int> ls{x.k.before};
                ls.insert(ls.end(),x.k.l.begin(),x.k.l.end());
                ls.push_back(x.k.after);
                const Line p=d.lines[ls[idx]],q=d.lines[ls[idx+1]];
                const double fa=x.a,fb=x.b;
                k.push_back([=](double t) {
                    double ph=fa+(fb-fa)*t;
                    double det=p.nr*q.nz-p.nz*q.nr,u=p.d(ph),v=q.d(ph);
                    double r=(u*q.nz-v*p.nz)/det,z=(p.nr*v-q.nr*u)/det;
                    const auto h=dmath::sincos(ph);
                    return V3{r*h.c,r*h.s,z};
                });
            }
            if(rising) return Loop(k.begin(),k.end());
            for(auto i=k.rbegin();i!=k.rend();++i) l.push_back(around(*i));
            return l;
        };
        auto P=vertices((*before)[0].k,(*before)[0].a).back();
        auto Q=vertices((*after)[0].k,(*after)[0].a).front();
        bool floor=Q.r>P.r;
        // Both traces keep their side: no swap of inside and outside, no axis at some angles.
        for(auto& x:*before) for(double f:{x.a,x.b})
            if((vertices(x.k,f).back().r<=tol)!=(P.r<=tol)) refuse("thread: end face touches the axis at some angles");
        for(auto& x:*after) for(double f:{x.a,x.b})
            if((vertices(x.k,f).front().r<=tol)!=(Q.r<=tol)) refuse("thread: end face touches the axis at some angles");
        Point inner=floor?P:Q;
        Loop bl=floor?trace(*after,false,false):trace(*before,true,true);
        std::vector<Loop> holes;
        if(inner.r>tol) holes.push_back(floor?trace(*before,true,true):trace(*after,false,false));
        s.face(bl,holes);
    }
}
}
