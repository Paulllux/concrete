// Cut edges of a free operation sequence: branches, nodes, loops, mesh and flux.
#include "solids/tangent_order.h"
#include "solids/bundle.h"
#include "telprofiel.h"
#include "solids/boundary_integral.h"
#include "solids/cut_cell.h"
#include "solids/rotated_blocks.h"
#include "solids/sign_block.h"
#include "filtercontrole.h"
#include <memory_resource>
#include <cstdlib>
#include <numeric>
#include <tuple>
#include "core/libm.h"

namespace wkern::freeform {
namespace boundary {
V operator+(V a,const V& b) { for (int j=0;j<3;++j) a[j]=a[j]+b[j]; return a; }
V operator-(V a,const V& b) { for (int j=0;j<3;++j) a[j]=a[j]-b[j]; return a; }
V operator*(V a,S b) { for (auto& x:a) x=x*b; return a; }
S in(const V& a,const V& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
V cross(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
V one(V a) { return a*(1/root(in(a,a))); }
V axis(int j) { V r{}; r[j]=1; return r; }
V transverse(const V& a) {
    int k=0;
    for (int j=1;j<3;++j) if (abs(a[j].h)<abs(a[k].h)) k=j;
    return one(cross(a,axis(k)));
}
bool zero(const V& a) { return !a[0].sign() && !a[1].sign() && !a[2].sign(); }
V vector(const Point& p) { return {number(p[0]),number(p[1]),number(p[2])}; }
Sample6 sample_point(const V& a) { return {a[0].h,a[1].h,a[2].h}; }
S from(const G& g) {
    auto x=algebra::Fraction(g.low,g.denominator);
    auto a=x.value();
    x=x-binary(a);
    auto b=x.value();
    auto c=(x-binary(b)).value();
    return S(a,b,c,upper(abs(c)*0x1p-52+algebra::round_off(g.high-g.low,g.denominator)));
}
P dot(const VecP& a,const V& v) { return a[0]*v[0]+a[1]*v[1]+a[2]*v[2]; }
P dot(const VecP& a,const VecP& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Chart round(V p,V x,V y,S r,V h={},S l=0) {
    Chart a;
    a.d=P(1,0,1);
    for (int j=0;j<3;++j) {
        P e(x[j],2*y[j],-x[j]);
        a.p[j]=a.d*p[j]+e*r;
        a.v[j]=a.d*h[j]+e*l;
    }
    return a;
}
Chart line(const V& c,const V& v) {
    Chart a; a.d=P(1); a.line=true;
    for (int j=0;j<3;++j) a.p[j]=P(c[j],v[j],0);
    return a;
}

Model make(const std::vector<Operation>& ops,bool local) {
    Model m;
    double largest=1;
    for (auto& b:ops) {
        if (b.fine) {
            auto& q=*b.fine;
            for (auto v:{&q.radius,&q.end_radius,&q.length,&q.sizes[0],&q.sizes[1],&q.sizes[2]})
                largest=std::max(largest,algebra::round_off(*v,q.denominator));
            continue;
        }
        for (auto x:b.sizes) largest=std::max(largest,double(x));
        largest=std::max({largest,double(b.radius),double(b.end_radius),double(b.length)});
    }
    m.scale=std::scalbn(1.,std::ilogb(largest));
    for (Id j=0;j<ops.size();++j) {
        auto& b=ops[j];
        auto p=vector(b.corner),w=vector(b.direction),sizes=vector(b.sizes);
        S r=number(b.radius),e=number(b.end_radius),h=number(b.length);
        if (b.fine) {
            auto& q=*b.fine;
            auto read=[&](const BigInt& x){return from({x,x,q.denominator});};
            auto norm=std::max({absolute(q.direction[0]).bits(),absolute(q.direction[1]).bits(),
                                absolute(q.direction[2]).bits()});
            for (int k=0;k<3;++k) {
                p[k]=read(q.corner[k]); sizes[k]=read(q.sizes[k]);
                w[k]=from({q.direction[k],q.direction[k],BigInt(1).shift(norm)});
            }
            r=read(q.radius); e=read(q.end_radius); h=read(q.length);
        }
        std::array<V,3> base{axis(0),axis(1),axis(2)};
        if (!local && b.rotation) {
            auto a=motion(*b.rotation,b.unit,200);
            V v;
            for (int k=0;k<3;++k) {
                for (int l=0;l<3;++l) base[l][k]=from(a[4*k+l]);
                v[k]=from(a[4*k+3]);
            }
            auto rotate=[&](V x){return base[0]*x[0]+base[1]*x[1]+base[2]*x[2];};
            p=rotate(p)+v;
            w=rotate(w);
        }
        if (!j) m.origin=p;
        S size=1/m.scale;
        p=(p-m.origin)*size;
        auto begin=Id(m.d.size());
        std::string name=std::to_string(j)+":";
        if (b.shape==Shape::box) {
            for (int k=0;k<3;++k) {
                auto n=base[k];
                m.d.push_back({Shape::box,j,name+"box-"+"xyz"[k],p,n*(-1)});
                m.d.push_back({Shape::box,j,name+"box+"+"xyz"[k],p+n*(sizes[k]*size),n});
            }
        } else if (b.shape==Shape::sphere) {
            m.d.push_back({b.shape,j,name+"sphere",p,{},r*size});
        } else {
            w=one(w);
            r=r*size; e=b.shape==Shape::cyl?r:e*size; h=h*size;
            if (!r.sign()) { p=p+w*h; w=w*(-1); std::swap(r,e); }
            name+=b.shape==Shape::cyl ? "cyl:":"cone:";
            m.d.push_back({b.shape,j,name+"lateral",p,w,r,h,(e-r)/h});
            m.d.push_back({Shape::box,j,name+"bottom",p,w*(-1)});
            m.d.push_back({Shape::box,j,name+"top",p+w*h,w});
        }
        // All leaves in an intersection together give one list of inequalities. The individual surfaces keep
        // their source leaf.
        if (b.kind==OpKind::section) m.ops.back().end=Id(m.d.size());
        else m.ops.push_back({b.kind,begin,Id(m.d.size())});
    }
    // A half-plane that occurs in several shapes gets one owner. All copies change together at a transition
    // through that plane.
    for (Id j=0;j<m.d.size();++j) {
        m.source.push_back(j); m.sense.push_back(1);
        auto& a=m.d[j];
        for (Id i=0;i<j;++i) {
            auto& b=m.d[i];
            if (m.source[i]!=i || a.shape!=b.shape || !zero(cross(a.w,b.w))) continue;
            if (a.shape==Shape::box) {
                if (b.f(a.p).sign()) continue;
                m.sense[j]=in(a.w,b.w).sign();
                auto v=a.p-b.p;
                b.span=std::max(b.span,upper(4+v[0].norm()+v[1].norm()+v[2].norm()));
            } else if (a.shape==Shape::sphere) {
                if ((a.r-b.r).sign() || !zero(a.p-b.p)) continue;
            } else if (a.lateral()) {
                if (!zero(cross(a.p-b.p,a.w))) continue;
                int sense=in(a.w,b.w).sign();
                auto z=in(a.p-b.p,b.w);
                if ((a.k-b.k*sense).sign() || (a.r-b.r-z*b.k).sign()) continue;
                // The common chart must contain both finite pieces. Every original keeps its own caps.
                auto t=z+a.h*sense;
                if (sense<0) std::swap(z,t);
                if ((t-b.h).sign()>0) b.h=t;
                if (z.sign()<0) {
                    b.p=b.p+b.w*z;
                    b.r=b.r+b.k*z;
                    b.h=b.h-z;
                }
                b.shared=true;
            } else continue;
            m.source[j]=i;
            break;
        }
    }
    return m;
}
}

}

namespace wkern::freeform::boundary {
struct Pair {
    std::shared_ptr<Branch> branch;
    std::vector<Bound> bounds;
    struct Clip { D third; std::vector<S> roots; };
    std::map<std::string,Clip> intersection_points;
};
using Pairs=std::vector<Pair>;

namespace fast=frans::kernel;
// In the generator the input error is bounded by 2^-50 times the row maximum. The remainder of every disk
// widens that maximum where needed.
double rest(S x) { return abs(x.m)+abs(x.l)+x.e; }
double error(const V& x) { return upper(rest(x[0])+rest(x[1])+rest(x[2])); }
double row_size(S x) {
    auto e=upper(rest(x));
    return e>=0 ? std::max(abs(x.h),0x1p50*e) : INFINITY;
}
int separate(S a,S b) {
    int s=fast::difference(a.h,b.h,upper(rest(a)+rest(b))).sign;
    if (s!=2) WK_DISK(s,(a-b).sign());
    return s;
}

// A plane parallel to a cylinder axis changes sign on the lateral only if its axis distance is strictly smaller
// than the radius.
bool one_sided(const D& a,const D& b,bool also_touch=false) {
    if (b.shape!=Shape::box || (a.shape!=Shape::sphere && a.shape!=Shape::cyl)) return false;
    auto n=sample_point(b.w);
    auto fn=error(b.w);
    if (a.shape==Shape::cyl) {
        int t=fast::perpendicular(n.data(),sample_point(a.w).data(),fn,error(a.w)).sign;
        if (t!=2) {
            WK_DISK(t,in(a.w,b.w).sign());
            return false;
        }
        if (in(a.w,b.w).sign()) return false;
    }
    int flank=fast::separation(sample_point(a.p).data(),sample_point(b.p).data(),n.data(),a.r.h,
                            upper(error(a.p)+error(b.p)+rest(a.r)),fn).sign;
    if (flank!=2) {
        WK_DISK(flank,(b.f(a.p)*b.f(a.p)-a.r*a.r).sign());
        WK_COUNT(pairing,semi);
        return flank>0;
    }
    auto z=b.f(a.p);
    int s=(z*z-a.r*a.r).sign();
    if (s) WK_COUNT(pairing,interval); else WK_COUNT(pairing,doubt);
    return s>(also_touch?-1:0);
}

void append(Pairs& r,Chart chart,const D* other=nullptr) {
    auto t=std::make_shared<Branch>();
    t->chart=std::move(chart);
    if (other) {
        t->f=t->chart.restrict(*other);
        t->linear=t->f.a.zero();
        if (t->linear && t->f.b.zero()) {
            // Parallel rulings. The ruling itself forms the edge.
            std::vector<S> roots;
            zeros(t->f.c,[&](S x){
                if (x.h>=1) return;
                // A simple root on a Bernstein part boundary can be enclosed by both children. A fixed
                // derivative on the envelope proves that at most one lies there.
                for (auto y:roots) if (!(x-y).sign() &&
                    t->f.c.off(x.ample((x-y).norm())).sign()) return;
                roots.push_back(x);
                V v;
                for (int j=0;j<3;++j) v[j]=t->chart.v[j](x)/t->chart.d(x);
                append(r,line(t->point(x,0)+v*.5,v*.5));
            });
            return;
        }
        t->height=true;
        if (!t->linear) {
            t->disc=t->f.disc();
            if (t->disc.zero()) return;
        }
    }
    auto& p=r.emplace_back();
    p.branch=t;
    p.bounds={{-1},{1}};
    if (other) {
        zeros(t->linear?t->f.b:t->f.a,[&](S x){p.bounds.push_back({x});});
        if (!t->linear) zeros(t->disc,[&](S x){p.bounds.push_back({x,true});});
        zeros(t->f.c,[&](S x){p.bounds.push_back({x});});
        zeros(t->f.a+t->f.b*2+t->f.c,[&](S x){p.bounds.push_back({x});});
    }
}
// For a plane almost through the cone apex the angle along a complete ruling can hardly vary. For a steep plane
// take the height as parameter. The second parameter covers a chord in direction w × n. Then X_t × X_y is a
// negative multiple of n and the branch has the same orientation -sign(F_y) as in the angle chart.
bool chord_chart(const D& a,const D& b,Pairs& r) {
    if (a.shape!=Shape::cone || b.shape!=Shape::box || !a.k.sign()) return false;
    auto v=cross(a.w,b.w);
    auto d=in(v,v);
    if (d.margin()<=.5 || !b.f(a.p-a.w*(a.r/a.k)).sign()) return false;
    auto u=cross(v,a.w)*(1/d);
    auto middle=a.p+a.w*(a.h*.5);
    auto half=(a.w-u*in(a.w,b.w))*(a.h*.5);
    // Half the chart width exceeds both end radii and so every radius in between. All solutions fall strictly
    // in 0<y<1.
    auto width=one(v)*(2*(a.r.norm()+(a.r+a.k*a.h).norm()));
    auto p=middle-u*b.f(middle)-width;
    Chart chart;
    chart.d=P(1);
    for (int j=0;j<3;++j) {
        chart.p[j]=P(p[j],half[j],0);
        chart.v[j]=P(2*width[j]);
    }
    append(r,std::move(chart),&a);
    return true;
}

Pairs slices(const D& a,const D& b) {
    Pairs r;
    // Touching gives no edge between the two surfaces here, but can split an edge with a third surface into two
    // pieces.
    if (one_sided(a,b,true)) return r;
    if (a.lateral()) {
        auto n=cross(a.w,b.w);
        auto u=b.lateral() && !zero(n)?one(n):transverse(a.w),v=cross(a.w,u);
        // Through the cone apex a cutting plane (or a second cone with the same apex) has complete rulings as
        // intersection. Solving for the height would only find the apex again.
        if (a.shape==Shape::cone && a.k.sign() &&
            (b.shape==Shape::box || (b.shape==Shape::cone && b.k.sign()))) {
            auto top=a.p-a.w*(a.r/a.k);
            if (b.shape==Shape::box ? !b.f(top).sign() : zero(top-(b.p-b.w*(b.r/b.k)))) {
                std::vector<V> points;
                for (int k:{-1,1}) {
                    auto foot=round(a.p,u*k,v*k,a.r);
                    auto edge=foot.restrict(b).c;
                    if (edge.zero()) continue;
                    zeros(edge,[&](S x){
                        if (x.h>=1) return;
                        V p;
                        for (int j=0;j<3;++j) p[j]=foot.p[j](x)/foot.d(x);
                        // A zero on a Bernstein part boundary can be reported by both children.
                        for (auto& other:points) if (zero(p-other)) return;
                        points.push_back(p);
                        auto q=p+(top-p)*(-a.h*a.k/a.r);
                        append(r,line((p+q)*.5,(q-p)*.5));
                    });
                }
                return r;
            }
        }
        for (int k:{-1,1}) {
            if (b.shape==Shape::box && zero(cross(a.w,b.w)) &&
                (!b.f(a.p).sign() || !b.f(a.p+a.w*a.h).sign())) {
                bool upper=b.f(a.p).sign()!=0;
                auto radius=upper?a.r+a.k*a.h:a.r;
                if (radius.sign()>0) append(r,round(upper?a.p+a.w*a.h:a.p,u*k,v*k,radius));
            } else append(r,round(a.p,u*k,v*k,a.r,a.w*a.h,a.k*a.h),&b);
        }
    } else if (a.shape==Shape::sphere) {
        V w;
        S z;
        if (b.shape==Shape::sphere) {
            auto diff=b.p-a.p;
            if (zero(diff)) return r;
            auto d=root(in(diff,diff));
            w=diff*(1/d); z=(a.r*a.r-b.r*b.r+d*d)/(2*d);
        } else { w=b.w; z=in(b.p-a.p,w); }
        auto q=a.r*a.r-z*z;
        if (q.sign()<=0) return r;
        auto u=transverse(w),v=cross(w,u);
        for (int k:{-1,1}) append(r,round(a.p+w*z,u*k,v*k,root(q)));
    } else {
        auto n=cross(a.w,b.w);
        if (zero(n)) return r;
        auto c=(cross(b.w,n)*in(a.p,a.w)+cross(n,a.w)*in(b.p,b.w))*(1/in(n,n));
        // The reach also covers parts far apart that lie on the same support plane.
        auto w=one(n);
        append(r,line(c+w*in(a.p-c,w),w*a.span));
    }
    return r;
}

// Cache per compute thread. The geometry and the fixed name both belong to a key. Only untrimmed arcs are
// independent of the other shapes.
bool same(S a,S b) { return a.h==b.h && a.m==b.m && a.l==b.l && a.e==b.e; }
bool same(const D& a,const D& b) {
    if (a.shape!=b.shape || a.name!=b.name || a.span!=b.span || !same(a.r,b.r) ||
        !same(a.h,b.h) || !same(a.k,b.k)) return false;
    for (int j=0;j<3;++j)
        if (!same(a.p[j],b.p[j]) || !same(a.w[j],b.w[j])) return false;
    return true;
}
Pairs& pairing(const D& a,const D& b) {
    struct Cell { D a,b; Pairs p; };
    thread_local std::map<std::pair<std::string,std::string>,Cell> cache;
    static const bool reuse=!environment_set("WKERN_NO_CACHE");
    if (!reuse || cache.size()>1024) cache.clear();
    auto& v=cache[{a.name,b.name}];
    if (!same(a,v.a) || !same(b,v.b)) v={a,b,slices(a,b)};
    return v.p;
}
struct Construction {
    BRep b;
    std::shared_ptr<CutBound> g;
    Model& m;
    std::pmr::monotonic_buffer_resource arena;
    std::pmr::vector<Bound> z;
    std::pmr::vector<int> signs;
    std::pmr::vector<SignBlock> blocks;
    std::vector<std::pair<Id,int>> sides;
    std::vector<CutCell> cell;
    bool nested=false;
    const std::vector<Operation>& ops;
    bool local;
    Construction(Model model,const std::vector<Operation>& source,bool common):g(std::make_shared<CutBound>()),m(g->model),z(&arena),signs(&arena),blocks(&arena),ops(source),local(common) {
        m=std::move(model);
        cell=cut_cells(m);
        nested=m.ops.size()!=ops.size();
        signs.resize(m.d.size()); z.reserve(m.d.size()*16+32);
        b.freeform=std::make_shared<Geometry>();
        b.freeform->cut_bound=g;
        static const bool avx=has_avx2();
        if (avx) {
            blocks.resize((m.d.size()+3)/4);
            for (Id j=0;j<m.d.size();++j) {
                auto& d=m.d[j];
                auto& t=blocks[j/4];
                auto set=[&](double* row,S x,double& size) {
                    row[j%4]=x.h;
                    size=std::max(size,row_size(x));
                };
                for (int k=0;k<3;++k) { set(t.p[k],d.p[k],t.distance); set(t.n[k],d.w[k],t.normal); }
                set(t.r,d.r,t.distance); set(t.k,d.k,t.slope);
                if (d.shape==Shape::box) t.face|=1<<(j%4);
            }
        }
    }
    Id node(const V& p) {
        for (Id j=0;j<g->knots.size();++j) {
            auto& q=g->knots[j];
            // Usually the first coordinate already distinguishes the nodes.
            if (separate(q[0],p[0])==2 && zero(q-p)) return j;
        }
        auto j=Id(g->knots.size()); g->knots.push_back(p); return j;
    }
    bool signs_at(const V& p,Id a,Id c) {
        bool more=false;
        auto x=sample_point(p);
        double scale=1;
        for (auto u:p) scale=std::max(scale,row_size(u));
        for (Id i=0;i<m.d.size();i+=4) {
            unsigned mask=0;
            if (!blocks.empty()) {
                auto& t=blocks[i/4];
                double d=std::max(t.distance,scale),n=t.normal,k=t.slope;
                if (std::max({d,n,k})<=fast::chart_bound)
                    mask=sign_block(t,x.data(),fast::face_side_delta*(n*d),
                                     fast::chart_delta*(d*d*n*n*k*k));
            }
            for (Id j=i;j<std::min(i+4,Id(m.d.size()));++j,mask>>=1) {
                if (j==a || j==c || m.source[j]!=j) continue;
                auto& d=m.d[j];
                int s=(mask&1)?1:(mask&16)?-1:2;
                if (blocks.empty()) {
                    auto q=sample_point(d.p),n=sample_point(d.w);
                    auto e=upper(error(p)+error(d.p)+rest(d.r));
                    s=d.shape==Shape::box ? fast::face_side(x.data(),q.data(),n.data(),e,error(d.w)).sign
                      : fast::chart(x.data(),q.data(),n.data(),d.r.h,d.k.h,e,error(d.w),upper(rest(d.k))).sign;
                }
                if (s!=2) {
                    WK_DISK(s,d.f(p).sign());
                    WK_COUNT(position,semi);
                    signs[j]=s;
                } else {
                    signs[j]=d.f(p).sign();
                    if (signs[j]) WK_COUNT(position,interval); else { WK_COUNT(position,doubt); more=true; }
                }
            }
        }
        return more;
    }
    void piece(const std::shared_ptr<Branch>& t,Id a,Id c,Bound l,Bound h,int branch) {
        S x=(l.t+h.t)*.5;
        if (t->height) {
            S d;
            if (!t->linear) {
                d=t->disc(x);
                if (d.sign()<=0) return;
                d=root(d);
            }
            auto y=t->y(x,branch,d);
            if (y.sign()<=0 || (1-y).sign()<=0) return;
        }
        auto p=t->point(x,branch);
        if (signs_at(p,a,c)) {
            if (auto row=bundle(m,ops,local,signs,a,c,*t,x,p)) {
                for (auto sector:*row) connect(t,l,h,branch,sector);
                return;
            }
        }
        auto mat=[&](int i,int j){return int(m.material(signs,a,i,c,j));};
        int mm=mat(-1,-1),mp=mat(-1,1),pm=mat(1,-1),pp=mat(1,1);
        int k=mm-mp-pm+pp;
        if (!k) return;
        int za=mm-pm+mp-pp,zc=mm-mp+pm-pp;
        int ori;
        if (t->height) ori=-(t->linear ? t->f.b.sign(x):branch);
        else {
            auto& chart=t->chart;
            V v;
            for (int i=0;i<3;++i) v[i]=chart.p[i].off(x)-p[i]*chart.d.off(x);
            ori=in(v,cross(m.d[a].normal(p),m.d[c].normal(p))).sign();
        }
        if (!ori) throw Unsupported("undecided orientation of active intersection arc");
        if (abs(k)==2) {
            // Two opposite material sectors each keep their own pair of half-edges on the same geometric arc.
            for (int i:{-1,1}) {
                int j=k>0?i:-i;
                connect(t,l,h,branch,{a,c,-i,-j,ori*i*j});
            }
        } else connect(t,l,h,branch,{a,c,za,zc,ori*k});
    }
    void connect(const std::shared_ptr<Branch>& t,Bound l,Bound h,int branch,Sector sector) {
        auto [a,c,za,zc,direction]=sector;
        auto i=node(t->point(l.t,branch,l.times)),j=node(t->point(h.t,branch,h.times));
        Id r=Id(g->arcs.size()),u=Id(b.half_edges.size());
        g->arcs.push_back({t,l,h,branch,a,c,direction});
        b.edges.push_back({i,j,u,u+1,{-1}});
        b.half_edges.push_back({i,none,u+1,none,r});
        b.half_edges.push_back({j,none,u,none,r});
        sides.emplace_back(a,za); sides.emplace_back(c,zc);
        if (direction<0) std::swap(sides[u],sides[u+1]);
    }
    void clip(Pair& e,Id a,Id c) {
        auto& t=*e.branch;
        auto part=cell[a];
        part.cut(cell[c]);
        if (t.chart.line) part.line(t.chart);
        if (part.empty()) return;
        z.assign(e.bounds.begin(),e.bounds.end());
        for (Id j=0;j<m.d.size();++j) if (j!=a && j!=c && m.source[j]==j) {
            if (nested && (cell[j].empty() || part.loose(cell[j]))) continue;
            if (t.height && !m.d[a].shared && m.d[j].op==m.d[a].op) continue;
            if (one_sided(m.d[a],m.d[j]) || one_sided(m.d[c],m.d[j]) ||
                one_sided(m.d[j],m.d[a]) || one_sided(m.d[j],m.d[c])) continue;
            if (e.intersection_points.size()>128) e.intersection_points.clear();
            auto& cache=e.intersection_points[m.d[j].name];
            if (!same(cache.third,m.d[j])) {
                auto q=t.chart.restrict(m.d[j]);
                auto slice=t.height?t.f.cut(q):q.c;
                Pair::Clip clip{m.d[j]};
                try { zeros(slice,[&](S x){clip.roots.push_back(x);}); }
                catch (const Split&) {
                    if (cell[j].empty() || part.loose(cell[j])) continue;
                    throw Unsupported("multiple triple intersection of "+m.d[a].name+" and "+m.d[c].name+" with "+m.d[j].name);
                }
                cache=std::move(clip);
            }
            for (auto x:cache.roots) z.push_back({x});
        }
        std::stable_sort(z.begin(),z.end(),[](auto& l,auto& h){
            return std::tie(l.t.h,l.t.m,l.t.l)<std::tie(h.t.h,h.t.m,h.t.l);
        });
        Id n=0;
        for (auto v:z) {
            if (n && separate(v.t,z[n-1].t)!=2) {
                WK_COUNT(order,semi);
                z[n++]=v;
            } else if (n && !(v.t-z[n-1].t).sign()) {
                WK_COUNT(order,doubt);
                if (v.times || (!z[n-1].times && v.t.e<z[n-1].t.e)) z[n-1]=v;
            } else {
                if (n) WK_COUNT(order,interval);
                z[n++]=v;
            }
        }
        for (Id i=1;i<n;++i) {
            piece(e.branch,a,c,z[i-1],z[i],1);
            if (t.height && !t.linear) piece(e.branch,a,c,z[i-1],z[i],-1);
        }
    }
    void arcs() {
        for (Id i=0;i<m.d.size();++i) for (Id j=0;j<i;++j) {
            if (m.source[i]!=i || m.source[j]!=j) continue;
            if (cell[i].empty() || cell[j].empty() || cell[i].loose(cell[j])) continue;
            Id a=i,c=j;
            // A constant ruling direction gives a lower degree for the leading coefficient of the equation.
            auto degree=[](const D& d){return d.shape==Shape::cyl?3:d.lateral()?2:d.shape==Shape::sphere?1:0;};
            if (degree(m.d[c])>degree(m.d[a])) std::swap(a,c);
            try {
                Pairs chords;
                auto& row=nested && chord_chart(m.d[a],m.d[c],chords) ? chords:pairing(m.d[a],m.d[c]);
                for (auto& e:row) clip(e,a,c);
            } catch (const Split&) {
                throw Unsupported("undecided intersection branch "+m.d[a].name+" and "+m.d[c].name);
            }
        }
    }
    void loops();
    void spheres();
    void areas();
};


void Construction::loops() {
    auto& h=b.half_edges;
    std::map<std::pair<Id,int>,Id> faces;
    std::multimap<std::pair<Id,Id>,Id> departure;
    std::vector<Id> f(h.size());
    for (Id j=0;j<h.size();++j) {
        auto [it,created]=faces.emplace(sides[j],Id(b.faces.size()));
        if (created) {
            Surface d{-1,0}; d.definition=sides[j].first;
            b.faces.push_back({d,sides[j].second,none});
        }
        f[j]=it->second;
        departure.emplace(std::make_pair(f[j],h[j].begin),j);
    }
    for (Id j=0;j<h.size();++j) {
        auto key=std::make_pair(f[j],h[h[j].opposite].begin);
        auto [a,c]=departure.equal_range(key);
        if (a==c) throw Unsupported("open edge loop on "+m.d[sides[j].first].name);
        // At a node with several exits the material lies on the left between the incoming and the next outgoing
        // branch.
        for (auto k=std::next(a);k!=c;++k)
            if (earlier(*g,sides[j].first,sides[j].second,key.second,
                      h[j].opposite,k->second,a->second)) a=k;
        h[j].next=a->second;
        departure.erase(a);
    }
    for (Id j=0;j<h.size();++j) if (h[j].loop==none) {
        Id l=Id(b.loops.size());
        b.faces[f[j]].loops.push_back(l);
        b.loops.push_back({j,f[j]});
        Id k=j;
        do {
            if (h[k].loop!=none) throw std::logic_error("duplicate intersection arc");
            h[k].loop=l;
            k=h[k].next;
        } while (k!=j);
    }
    spheres();
    for (Id j=0;j<b.faces.size();++j) if (b.faces[j].shell==none) {
        Id s=Id(b.shells.size());
        auto& row=b.shells.emplace_back().faces;
        b.faces[j].shell=s;
        row.push_back(j);
        for (Id k=0;k<row.size();++k) for (Id l:b.faces[row[k]].loops) {
            Id u=b.loops[l].begin,t=u;
            do {
                Id v=f[h[t].opposite];
                if (b.faces[v].shell==none) { b.faces[v].shell=s; row.push_back(v); }
                t=h[t].next;
            } while (t!=u);
        }
    }
}

void Construction::spheres() {
    g->circuits.resize(m.d.size());
    for (Id a=0;a<m.d.size();++a) {
        auto& d=m.d[a];
        if (d.shape!=Shape::sphere || m.source[a]!=a) continue;
        V outer{};
        double best=-1,inner=-1;
        int sense=0;
        bool edge=false;
        for (auto& f:b.faces) if (f.surface.definition==a) edge=true;
        auto attempt=[&](V u) {
            auto p=d.p+u*d.r;
            signs_at(p,a,none);
            double margin=1e30;
            for (Id j=0;j<m.d.size();++j) if (j!=a && m.source[j]==j) {
                if (!signs[j]) return;
                margin=std::min(margin,abs(m.d[j].f(p).h));
            }
            int z=int(m.material(signs,a,-1,none,0))-int(m.material(signs,a,1,none,0));
            if (z && margin>inner) { inner=margin; sense=z; }
            if (!z && margin>best) { best=margin; outer=u; }
        };
        for (int j=0;j<3;++j) for (int k:{-1,1}) attempt(axis(j)*k);
        for (int j=0;j<32;++j) attempt(one(V{double((j*7)%17-8),double((j*11)%23-11),double(j-15)}));
        if (edge && best<0) {
            for (auto& e:g->arcs) if (e.a==a || e.b==a) {
                auto p=e.branch->point((e.l.t+e.h.t)*.5,e.z);
                auto x=one(p-d.p),n=m.d[e.a==a?e.b:e.a].normal(p);
                auto v=one(n-x*in(n,x));
                for (double t=.25;t>1e-18;t*=.125) {
                    attempt(one(x+v*t)); attempt(one(x-v*t));
                    if (best>=0) break;
                }
                if (best>=0) break;
            }
        }
        if (best>=0) d.pole=outer;
        else if (edge || !sense) throw Unsupported("no free pole on sphere chart");
        else {
            Surface dr{-1,0}; dr.definition=a;
            b.faces.push_back({dr,sense,none});
            g->circuits[a]=sense;
        }
    }
}

// The angle a in (-pi,pi) with tan(a/2) = t.
S angle(S t) {
    if (!t.sign()) return S().ample(2*t.norm());
    const algebra::volume::Series zero{192,{{}}};
    auto w=atan(zero.constant(range(t)))*2;
    return from({w.c[0].l,w.c[0].h,BigInt(1).shift(w.bits)});
}

// Gauss-Bonnet on the unit sphere: area + (geodesic curvature + turning at the corners, face on the left) = 2 pi chi.
// A circle at height z above the center has curvature z dphi along its azimuth phi. The Euler characteristic is the
// number of loops modulo 2, so the area is known modulo 4 pi and lies in (0, 4 pi). No projection pole, so a face that
// misses only a tiny cap costs as much as any other.
S circle_area(const BRep& b,const CutBound& g,const Face& f) {
    auto& d=g.model.d[f.surface.definition];
    const auto size=1/d.r,full=angle(1)*8;
    struct Side { V center,axis; };
    S sum;
    for (Id l:f.loops) {
        const Id begin=b.loops[l].begin;
        Id h=begin;
        // The circle of an edge, its axis such that the edge runs counterclockwise.
        auto circle=[&](Id i) {
            auto& t=*g.arcs[b.half_edges[i].edge].branch;
            const V p=t.point(1,0),q=t.point(-1,0),c=(p+q)*.5;
            return Side{c,one(cross(t.point(0,0)-c,p-c))*(b.edges[b.half_edges[i].edge].forward==i?1:-1)};
        };
        auto a=circle(h);
        do {
            auto& e=g.arcs[b.half_edges[h].edge];
            sum=sum+in(a.axis,a.center-d.p)*size*(angle(e.h.t)-angle(e.l.t));
            h=b.half_edges[h].next;
            const auto c=circle(h);
            const auto& x=g.knots[b.half_edges[h].begin];
            const V u=one(cross(a.axis,x-a.center)),v=one(cross(c.axis,x-c.center));
            sum=sum+angle(in(x-d.p,cross(u,v))*size/(1+in(u,v)));
            a=c;
        } while (h!=begin);
    }
    S area=full*(double(f.loops.size())*.5)-sum*f.sense;
    while (area.sign()<0) area=area+full;
    while ((area-full).sign()>0) area=area-full;
    if (!area.sign() || !(area-full).sign()) throw Split{};
    return area*d.r*d.r*f.sense;
}

void Construction::areas() {
    for (Id j=0;j<m.d.size();++j) if (auto& d=m.d[j];d.shape==Shape::sphere) {
        bool circles=false;
        for (auto& e:g->arcs) if (e.a==j || e.b==j) {
            circles=!e.branch->height;
            if (!circles) break;
        }
        if (!circles) continue;
        try {
            S sum;
            for (auto& f:b.faces) if (f.surface.definition==j) sum=sum+circle_area(b,*g,f);
            d.area=sum;
            d.circles=true;
        } catch (const Split&) {}  // a cusp: the turning is undecided, the free pole stays
    }
}

// If two provably different ends of a straight edge round to the same mesh point in all three components, this
// also holds for every intermediate sample on the segment.
bool vanishes(const BRep& b,const CutBound& g) {
    auto& m=g.model;
    for (Id j=0;j<b.edges.size();++j) if (g.arcs[j].branch->chart.line) {
        auto& e=b.edges[j];
        auto a=g.knots[e.a],c=g.knots[e.b];
        if (zero(a-c)) continue;
        auto p=m.origin+a*m.scale,q=m.origin+c*m.scale;
        if (one_blend(p[0],q[0]) && one_blend(p[1],q[1]) &&
            one_blend(p[2],q[2])) return true;
    }
    return false;
}

Mesh mesh(const BRep& b,const CutBound& g,int density,bool repair) {
    auto& m=g.model;
    Mesh n;
    auto set=[&](V p){
        auto j=Id(n.samples.size());
        n.samples.push_back(sample_point(m.origin+p*m.scale));
        return j;
    };
    std::vector<MeshChart> charts;
    for (auto& f:b.faces) {
        auto& a=m.d[f.surface.definition];
        charts.push_back({a.shape,sample_point(m.origin+a.p*m.scale),sample_point(a.w),
                           (a.r*m.scale).h,(a.h*m.scale).h,
                           (a.r+a.k*a.h).sign()?((a.r+a.k*a.h)*m.scale).h:0.,sample_point(a.pole),
                           (density==2 || density==8) && a.shape==Shape::cyl});
    }
    std::vector<std::vector<Id>> rows;
    auto& h=b.half_edges;
    std::vector<Id> knots(h.size(),none);
    for (Id j=0;j<h.size();++j) if (knots[j]==none) {
        Id v=set(g.knots[h[j].begin]),t=j;
        do { knots[t]=v; t=h[h[t].opposite].next; } while (t!=j);
    }
    for (Id j=0;j<g.arcs.size();++j) {
        auto& a=g.arcs[j];
        auto& row=rows.emplace_back();
        row.push_back(knots[2*j]);
        if (!a.branch->chart.line) {
            auto sample_pt=[&](double u) {
                auto t=(1-dmath::cos(u*pi_d))*.5;
                return a.branch->point(a.l.t+(a.h.t-a.l.t)*t,a.z);
            };
            int count=density*std::max(3,int(std::ceil((a.h.t-a.l.t).h*24)));
            // An extra sample on a very short arc can coincide with an end point after rounding. In the display
            // use one chord if both the arc parameter and the distances are small.
            if ((a.h.t-a.l.t).norm()<1e-11 && b.edges[j].a!=b.edges[j].b) {
                auto p=g.knots[b.edges[j].a];
                auto v=g.knots[b.edges[j].b]-p,u=sample_pt(.5)-p;
                if (in(v,v).norm()<1e-22 && in(u,u).norm()<1e-22) count=1;
            }
            for (int k=1;k<count;++k) row.push_back(set(sample_pt(double(k)/count)));
        }
        row.push_back(knots[2*j+1]);
    }
    edge_mesh(b,charts,rows,n,repair);
    return n;
}


// Antiderivatives of X/3. The translation C contributes C.(X × dX)/6. Choose the apex for a cone, the free
// projection pole for a sphere.
V center(const D& d) {
    return d.shape==Shape::cone ? d.p-d.w*(d.r/d.k):d.p;
}
S supplement(const D& d,const V& x,const V& dx,S third) {
    if (d.circles) return {};
    if (d.shape==Shape::sphere) {
        auto u=x-d.p;
        return -d.r*d.r*in(d.pole,cross(u,dx))/(3*(d.r-in(d.pole,u)));
    }
    if (d.shape==Shape::cyl) {
        auto u=x-d.p;
        return -in(d.w,u)*in(d.w,cross(u,dx))*third;
    }
    return {};
}
S part(const Model& m,const Arc& e,Bound l,Bound r,bool fine) {
    auto& a=m.d[e.a];
    auto& b=m.d[e.b];
    // The common translation cancels before the integration. The cross product is the same for both sides of
    // the arc.
    const S third=S(1)/3;
    const V difference=(center(a)-center(b))*(third*.5);
    return along([&](const V& p,const V& v) {
        return in(difference,cross(p,v))+supplement(a,p,v,third)-supplement(b,p,v,third);
    },e,l,r,fine,e.direction);
}
G compute(const CutBound& g,std::size_t bits) {
    auto& m=g.model;
    if (bits>192) throw Unsupported("edge interval does not decide the rounding");
    S sum;
    for (auto& e:g.arcs) sum=sum+part(m,e,e.l,e.h,bits>96);
    for (auto& d:m.d) if (d.circles) sum=sum+d.area*d.r/3;
    G out=g.arcs.empty()?G{}:range(sum*m.scale*m.scale*m.scale);
    for (Id j=0;j<m.d.size();++j) if (g.circuits[j]) {
        auto r=m.d[j].r*m.scale;
        auto pi=from(algebra::volume::cylinder(1,1,160));
        out=out+range(pi*r*r*r*4*g.circuits[j]/3);
    }
    return out;
}
} // namespace wkern::freeform::boundary

namespace wkern::freeform {
// Axial field z w with z measured from the sphere center. The cylinder wall contributes nothing. On the two
// half spheres the projection together gives 2 sqrt(R²-ρ²) dA. The boundary antiderivative is 2 (R³-z³) dφ/3,
// continuous on the axis after division by ρ². The closing arc on the equator counts separately.
algebra::volume::Bounds sphere_edge_flux(Coord R0,Coord r0,const algebra::Real& distance,
                                     int inner,int outer,std::size_t bits) try {
    using namespace boundary;
    namespace i=algebra::volume;
    if (bits>192) throw Unsupported("sphere edge interval does not decide the rounding");
    auto scale=std::scalbn(1.,std::ilogb(double(std::max(R0,r0))));
    S R=number(R0)/scale,r=number(r0)/scale;
    S d=from(i::bounds(distance,192))/scale;
    S A=R*R-(d-r)*(d-r),B=(d+r)*(d+r)-R*R;
    auto whole=[&](int sense){return sense ? i::sphere(R0,bits)*sense:G{};};
    if (inner==outer) return whole(inner);
    if (A.sign()<=0) return whole(d.h>r.h?outer:inner);
    // t=tan(θ/2) on the first half and cot(θ/2) on the second. The turning points have a quadratic local
    // parameter u.
    auto piece=[&](bool second,S l,S h,bool times) {
        if (!(h-l).sign()) return S{};
        S delta=h-l;
        auto f=[&](S u) {
            S t=l+delta*(times?u*u:u);
            S dt=times?2*delta*u:delta;
            S w=1/(1+t*t);
            S z;
            if (times) z=u*root((t+l)*delta*(second?A:-B)*w);
            else if (!B.sign()) z=(second?t:S(1))*root(A*w);
            else z=root((second?A*t*t-B:A-B*t*t)*w);
            S cosine=(second?t*t-1:1-t*t)*w;
            return (z+R*R/(R+z))*r*(r-d*cosine)*2*w*dt;
        };
        return integral(f,bits>96)*(delta.h<0?-1:1);
    };
    S edge_part;
    auto pi=from(i::cylinder(1,1,180));
    S angle;
    if (B.sign()>0) {
        if ((A-B).sign()<=0) edge_part=piece(false,root(A/B),0,true);
        else edge_part=piece(false,0,1,false)+piece(true,root(B/A),1,true);
        S x=R*R+d*d-r*r;
        S t=root(A*B)/(2*R*d+(x.h<0?-x:x));
        angle=boundary::angle(t);
        if (x.h<0) angle=pi-angle;
    } else edge_part=piece(false,0,1,false)+piece(true,0,1,false);
    auto v=(R*R*R*(angle*inner+(pi-angle)*outer)+edge_part*(inner-outer))*4/3;
    return range(v*scale*scale*scale);
} catch (const boundary::Split&) {
    throw Unsupported("undecided sphere edge");
}

std::optional<BRep> cut_edge(const std::vector<Operation>& ops,bool local) {
    if (ops.empty() || ops[0].kind!=OpKind::base) return {};
    for (auto& b:ops) {
        if (b.axis_placement || (b.shape!=Shape::box && b.shape!=Shape::sphere && b.shape!=Shape::cyl && b.shape!=Shape::cone) ||
            (b.kind!=OpKind::base && b.kind!=OpKind::min && b.kind!=OpKind::cut &&
             b.kind!=OpKind::plus && b.kind!=OpKind::section)) return {};
    }
    try {
        boundary::Construction o(boundary::make(ops,local),ops,local);
        o.arcs();
        o.loops();
        o.areas();
        auto& g=*o.b.freeform;
        g.unit=ops[0].unit;
        if (local) g.rotation=ops[0].rotation;
        g.compute=[r=o.g](std::size_t bits) { return boundary::compute(*r,bits); };
        g.mesh=[r=o.g](const BRep& bound) {
            // First keep all four original samplings. Only then may adjacent edge samples coincide.
            for (int trial=0;;++trial) {
                try { return boundary::mesh(bound,*r,1<<(trial%4),trial>=4); }
                catch (const std::runtime_error&) {
                    if (trial==7) {
                        if (boundary::vanishes(bound,*r))
                            throw Unsupported("positive edge vanishes on the binary64 mesh");
                        throw;
                    }
                }
                catch (const boundary::Split&) { throw Unsupported("undecided sampling"); }
            }
        };
        return std::move(o.b);
    } catch (const boundary::Split&) { throw Unsupported("undecided separation of intersection branches"); }
}

std::size_t edge_nodes(const BRep& b) { return b.freeform->cut_bound->knots.size(); }
std::string check_cut_edge(const BRep& b) {
    auto& g=*b.freeform->cut_bound;
    auto& h=b.half_edges;
    if (h.size()!=2*g.arcs.size() || b.edges.size()!=g.arcs.size()) return "number of intersection arcs";
    std::vector<bool> seen(h.size()),loop(b.loops.size()),face(b.faces.size()),point(g.knots.size());
    for (Id s=0;s<b.shells.size();++s) for (Id j:b.shells[s].faces) {
        if (j>=face.size() || face[j]) return "free shell reference";
        face[j]=true;
        auto& v=b.faces[j];
        Id d=v.surface.definition;
        if (d>=g.model.d.size() || v.shell!=s || std::abs(v.sense)!=1) return "unknown surface";
        if (v.loops.empty() && g.circuits[d]!=v.sense) return "no boundary";
        for (Id l:v.loops) {
            if (l>=loop.size() || loop[l] || b.loops[l].face!=j) return "unknown loop";
            loop[l]=true;
            Id start=b.loops[l].begin,k=start;
            do {
                if (k>=h.size() || seen[k] || h[k].loop!=l || h[k].opposite!=(k^1) || h[k].edge!=k/2)
                    return "unknown half-edge";
                seen[k]=true;
                auto& e=g.arcs[k/2];
                auto& r=b.edges[k/2];
                Id p=h[k].begin,n=h[k].next;
                if (r.forward!=2*(k/2) || r.back!=r.forward+1 || p>=point.size() || p!=(k%2?r.b:r.a) ||
                    n>=h.size() || h[n].begin!=h[k^1].begin) return "open cut edge";
                if (d!=((k%2==0)==(e.direction==1)?e.a:e.b) || g.model.d[d].f(g.knots[p]).sign())
                    return "node off the cut surface";
                point[p]=true;
                k=n;
            } while (k!=start);
        }
    }
    for (auto r:{&seen,&loop,&face,&point}) if (std::find(r->begin(),r->end(),false)!=r->end()) return "loose cut edge";
    return {};
}

void edge_names(const BRep& b,Names& names) {
    auto& g=*b.freeform->cut_bound;
    auto name=[&](Id i){return g.model.d[i].name;};
    for (auto& v:b.faces) names.faces.push_back(name(v.surface.definition));
    std::map<std::string,std::vector<Id>> parts;
    for (auto& e:g.arcs) {
        auto a=name(e.a),c=name(e.b);
        if (a>c) std::swap(a,c);
        parts[a+"|"+c].push_back(Id(names.edges.size()));
        names.edges.emplace_back(a+"|"+c);
    }
    for (auto& p:parts) if (p.second.size()>1) {
        auto follow=[&](Id j) {
            auto& r=b.edges[j];
            auto a=boundary::sample_point(g.knots[r.a]),c=boundary::sample_point(g.knots[r.b]);
            if (a>c) std::swap(a,c);
            return std::make_pair(a,c);
        };
        std::stable_sort(p.second.begin(),p.second.end(),[&](Id a,Id c){return follow(a)<follow(c);});
        Id k=0;
        for (Id j:p.second) names.edges[j]+="#"+std::to_string(++k);
    }
}
}

