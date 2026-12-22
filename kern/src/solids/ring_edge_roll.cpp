// Roll edge: fillet of circular edges with a rolling circle in the profile, via offset circles and touch
// points.
#include "solids/ring_edge.h"
#include "csg/csg.h"
#include "solids/radical.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
namespace i=algebra::volume;
using Z=BigInt;
using Q=algebra::Fraction;
using P=mold::Point3;
using R=Radical;
using Row=std::vector<Id>;
using Vec=std::array<double,3>;
constexpr Coord limit=1000000000;

struct Arc {
    P p,c; // start point and center in the perpendicular plane
    Coord r;
    int sense;
    Id source;
};

struct Touch {
    P point[2],middle;
    Coord d=0;
    Id op=none;
};

struct Profile {
    int k,u,v;
    Point n{},a,b;
    Coord r,s,low,high;
    Id bottom_source=0,top_source=0;
    OpKind kind;
    std::vector<Arc> arcs;

    // Intersect the offset circles without normalizing the connecting line. The sign of the perpendicular
    // coordinate chooses the right ruling.
    bool touch(Touch& q,int flank) const {
        const auto d=q.d;
        const auto l=kind==OpKind::plus ? r+d:r-d;
        const auto h=kind==OpKind::cut ? s-d:s+d;
        if (l<=0 || h<=0) return false;
        const Z x=Z(b[u])-a[u],y=Z(b[v])-a[v],w=x*x+y*y;
        const Z t=w+Z(l)*l-Z(h)*h,f=4*w*l*l-t*t;
        if (f.sign()<=0) return false;
        q.middle[u]=Surd(2*w*a[u]+x*t,-flank*y,f,2*w);
        q.middle[v]=Surd(2*w*a[v]+y*t,flank*x,f,2*w);
        for (auto j:{u,v}) {
            const auto& m=q.middle[j];
            auto project=[&](Coord c,Coord radius,Coord distance) {
                return Surd(m.a*radius+m.d*c*(distance-radius),m.b*radius,m.c,m.d*distance);
            };
            q.point[0][j]=project(a[j],r,l);
            q.point[1][j]=project(b[j],s,h);
        }
        return true;
    }

    bool choose(const Operation& op,Id nr,const P& p) const {
        auto [from,until]=op.edges[nr];
        if (op.scale!=1 && op.scale!=1000) throw std::invalid_argument("scale of edge choice");
        if (from[k]>until[k]) std::swap(from,until);
        if (from[k]!=low*op.scale || until[k]!=high*op.scale) return false;
        for (int j:{u,v}) {
            if (from[j]!=until[j] || from[j]<-limit*op.scale || from[j]>limit*op.scale) return false;
            const auto m=from[j]*(10000/op.scale);
            if (compare(p[j],Surd(m-6,0,0,10000))<0 ||
                compare(p[j],Surd(m+6,0,0,10000))>0) return false;
        }
        return true;
    }

    bool make(const std::vector<Operation>& ops,std::vector<Ignored>& missed) {
        const auto& A=ops[0];
        const auto& B=ops[1];
        kind=B.kind;
        if (kind!=OpKind::cut && kind!=OpKind::plus && kind!=OpKind::min) return false;
        for (const auto* op:{&A,&B})
            if (op->shape!=Shape::cyl || op->rotation || op->axis_placement || op->unit!=1 ||
                op->radius<=0 || op->radius>limit || op->length<=0 || op->length>limit ||
                std::any_of(op->corner.begin(),op->corner.end(),[](auto x){return x<-limit || x>limit;}))
                return false;
        k=0;
        while (k<3 && !A.direction[k]) ++k;
        if (k==3 || !B.direction[k]) return false;
        u=(k+1)%3; v=(k+2)%3; n[k]=1;
        if (A.direction[u] || A.direction[v] || B.direction[u] || B.direction[v]) return false;
        a=A.corner; b=B.corner; r=A.radius; s=B.radius;
        if (A.direction[k]<0) a[k]-=A.length;
        if (B.direction[k]<0) b[k]-=B.length;
        const Coord h=a[k]+A.length,g=b[k]+B.length;
        if (kind==OpKind::plus && (a[k]!=b[k] || h!=g)) return false;
        if (kind==OpKind::min && (a[k]<b[k] || h>g)) return false;
        low=std::max(a[k],b[k]);
        high=std::min(h,g);
        if (low>=high) return false;
        if (b[k]>a[k]) bottom_source=1;
        if (g<h) top_source=1;
        a[k]=b[k]=0;
        Touch start{},end{};
        const int side_ix=kind==OpKind::cut?-1:1;
        if (!touch(start,side_ix) || !touch(end,-side_ix)) return false;
        for (Id j=2;j<ops.size();++j) {
            const auto& op=ops[j];
            if (op.kind!=OpKind::fillet || op.choice!=Choice::edges ||
                op.radius<=0 || op.radius>limit || op.unit!=1) return false;
            for (Id nr=0;nr<op.edges.size();++nr) {
                const bool l=choose(op,nr,start.middle),h0=choose(op,nr,end.middle);
                if (l && h0) throw Unsupported("two rulings in the same print cell");
                if (!l && !h0) {
                    missed.push_back({j,nr,"no shared ruling"});
                    continue;
                }
                auto& q=l?start:end;
                if (q.op==none) { q.op=j; q.d=op.radius; }
                else if (q.op!=j) missed.push_back({j,nr,"edge already filleted"});
            }
        }
        if (!start.d && !end.d) return false;
        if (!touch(start,side_ix) || !touch(end,-side_ix))
            throw Unsupported("fillet past the touch limit of both cylinders");
        const int roll=kind==OpKind::plus?-1:1;
        arcs.push_back({start.point[0],{a[0],a[1],a[2]},r,1,0});
        if (end.d) arcs.push_back({end.point[0],end.middle,end.d,roll,end.op});
        arcs.push_back({end.point[1],{b[0],b[1],b[2]},s,kind==OpKind::min?-1:1,1});
        if (start.d) arcs.push_back({start.point[1],start.middle,start.d,roll,start.op});
        return true;
    }

    static R rad(const Surd& x) {
        auto q=R(Q(x.a,x.d));
        if (x.b.sign()) q=q+R::root(x.c)*Q(x.b,x.d);
        return q;
    }

    static algebra::Point point(const P& p,const P& origin={}) {
        std::array<R,3> c;
        for (int j=0;j<3;++j) c[j]=rad(p[j])-rad(origin[j]);
        return radical_point(c,{},R{});
    }

    // Flux of z n from the two cap loops. Per directed circular arc twice the area contribution is det(c,e-p) +
    // r² Δθ.
    i::Bounds flux(std::size_t bits) const {
        const i::Series zero{bits+32,{{}}};
        const auto pi=4*atan(zero.constant(1));
        auto number=[&](const Surd& x) {
            auto w=zero.constant(i::bounds(Q(x.a,x.d)));
            if (x.b.sign()) w=w+root(zero.constant(x.c))*x.b/x.d;
            return w;
        };
        auto sum=zero;
        for (Id j=0;j<arcs.size();++j) {
            const auto& arc=arcs[j];
            const auto& p=arc.p;
            const auto& e=arcs[(j+1)%arcs.size()].p;
            const auto& c=arc.c;
            const auto x=number(c[u]),y=number(c[v]);
            const auto a0=number(p[u])-x,a1=number(p[v])-y;
            const auto b0=number(e[u])-x,b1=number(e[v])-y;
            const auto ax=rad(p[u])-rad(c[u]),ay=rad(p[v])-rad(c[v]);
            const auto bx=rad(e[u])-rad(c[u]),by=rad(e[v])-rad(c[v]);
            const int s0=(ax*by-ay*bx).sign()*arc.sense,c0=(ax*bx+ay*by).sign();
            const auto sine=(a0*b1-a1*b0)*arc.sense,cosine=a0*b0+a1*b1;
            const Z r2=Z(arc.r)*arc.r;
            auto angle=c0<0 ? pi-2*atan(sine/(r2-cosine)):2*atan(sine/(r2+cosine));
            if (c0>=0 && s0<0) angle=angle+2*pi;
            sum=sum+x*(b1-a1)-y*(b0-a0)+angle*(r2*arc.sense);
        }
        return i::Bounds{sum.c[0].l,sum.c[0].h,Z(2).shift(zero.bits)}*(high-low);
    }

    void bound(BRep& out,Names* names) const {
        auto& g=*out.freeform;
        auto& shell=out.shells.emplace_back();
        std::vector<P> knots;
        const auto m=Id(arcs.size());
        for (auto z:{low,high}) for (const auto& arc:arcs) {
            auto p=arc.p;
            p[k]=z;
            g.knots.push_back(point(p));
            knots.push_back(p);
        }
        auto face=[&](algebra::Surface surface,int sense,std::string name) {
            Surface d{-1,0};
            d.definition=Id(g.surfaces.size());
            shell.faces.push_back(d.definition);
            out.faces.push_back({d,sense,0,{}});
            g.surfaces.push_back(std::move(surface));
            if (names) names->faces.push_back(std::move(name));
        };
        for (Id j=0;j<m;++j) {
            const auto& arc=arcs[j];
            const auto maker=std::to_string(arc.source);
            if (arc.source<2) face(algebra::cylinder(arc.source?b:a,n,arc.r),arc.sense,maker+":cyl:lateral");
            else {
                // In the local roll chart the axis stays an integer. The translation and the two tangents are
                // algebraic.
                face(algebra::cylinder({},n,arc.r),arc.sense,maker+":fillet:lateral");
                EndCap chart{n,0,{}};
                chart.center=std::make_shared<const algebra::Point>(point(arc.c));
                for (Id r0:{j,(j+1)%m}) for (Id p:{r0,r0+m})
                    chart.local.emplace(p,point(knots[p],arc.c));
                g.caps.emplace(j,std::move(chart));
            }
        }
        face(algebra::face(n,low),-1,std::to_string(bottom_source)+":cyl-"+"xyz"[k]);
        face(algebra::face(n,high),1,std::to_string(top_source)+":cyl+"+"xyz"[k]);
        std::map<std::pair<Id,Id>,Id> open;
        auto& hh=out.half_edges;
        auto loop=[&](Id f,const Row& row) {
            const auto l=Id(out.loops.size()),start=Id(hh.size());
            out.loops.push_back({start,f});
            out.faces[f].loops.push_back(l);
            for (Id j=0;j<row.size();++j) {
                const auto p=row[j],q=row[(j+1)%row.size()],h=Id(hh.size());
                hh.push_back({p,h+1,none,l,none});
                auto it=open.find({q,p});
                if (it==open.end()) {
                    open.emplace(std::pair{p,q},h);
                    continue;
                }
                const Id t=it->second;
                open.erase(it);
                hh[h].opposite=t;
                hh[t].opposite=h;
                hh[h].edge=hh[t].edge=Id(out.edges.size());
                Curve c{-1};
                const auto neighbor=out.loops[hh[t].loop].face;
                if (f>=m || (!g.caps.count(f) && !g.caps.count(neighbor))) {
                    c.definition=Id(g.curves.size());
                    g.curves.emplace_back(g.surfaces[neighbor],g.surfaces[f]);
                } else c.axis=k; // straight ruling between the two exact touch points
                out.edges.push_back({q,p,t,h,c});
            }
            hh.back().next=start;
        };
        Row lower(m),upper(m);
        for (Id j=0;j<m;++j) {
            const Id e=(j+1)%m;
            loop(j,{j,e,e+m,j+m});
            lower[m-1-j]=j;
            upper[j]=j+m;
        }
        loop(m,lower);
        loop(m+1,upper);
        if (!open.empty()) throw std::logic_error("open filleted cylinder profile");
        if (names) mold::label_edges(out,knots,*names);
    }

    Mesh mesh() const {
        Mesh out;
        const double pi=pi_d;
        for (Id j=0;j<arcs.size();++j) {
            const auto& arc=arcs[j];
            const auto& e=arcs[(j+1)%arcs.size()].p;
            const double x=arc.c[u].value(),y=arc.c[v].value(),radius=double(arc.r);
            auto angle=[&](const P& p){return dmath::atan2(p[v].value()-y,p[u].value()-x);};
            const double begin=angle(arc.p);
            double width=arc.sense*(angle(e)-begin);
            if (width<=0) width+=2*pi;
            const Id steps=std::max(Id(2),Id(std::ceil(width*std::max(8.,std::sqrt(radius)/80))));
            for (Id h=0;h<steps;++h) {
                const double t=begin+arc.sense*width*h/steps;
                Vec p{};
                p[u]=h?x+radius*dmath::cos(t):arc.p[u].value();
                p[v]=h?y+radius*dmath::sin(t):arc.p[v].value();
                p[k]=double(low);
                out.samples.push_back(p);
            }
        }
        const Id m=Id(out.samples.size());
        for (Id j=0;j<m;++j) {
            auto p=out.samples[j];
            p[k]=double(high);
            out.samples.push_back(p);
            const auto e=(j+1)%m;
            out.triangles.push_back({j,e,e+m});
            out.triangles.push_back({j,e+m,j+m});
        }
        // Clip ears on the planar mesh. The concave rolls are part of the same ordered contour as the original
        // arcs.
        Row active(m);
        std::iota(active.begin(),active.end(),0U);
        auto side=[&](Id p,Id q,Id r0) {
            const auto& o=out.samples[p];
            const auto& l=out.samples[q];
            const auto& h=out.samples[r0];
            return (l[u]-o[u])*(h[v]-o[v])-(l[v]-o[v])*(h[u]-o[u]);
        };
        while (active.size()>2) {
            const auto n0=Id(active.size());
            for (Id j=0;j<n0;++j) {
                Id p=active[(j+n0-1)%n0],q=active[j],t=active[(j+1)%n0];
                if (side(p,q,t)<=0) continue;
                if (std::any_of(active.begin(),active.end(),[&](Id h) {
                    return h!=p && h!=q && h!=t && side(p,q,h)>=0 && side(q,t,h)>=0 && side(t,p,h)>=0;
                })) continue;
                out.triangles.push_back({p,t,q});
                out.triangles.push_back({p+m,q+m,t+m});
                active.erase(active.begin()+j);
                break;
            }
            if (active.size()==n0) throw std::logic_error("crossing profile mesh after fillet");
        }
        return out;
    }
};
} // namespace

std::optional<BRep> roll_edge(const std::vector<Operation>& ops,Names* names) {
    if (ops.size()<3 || ops[0].shape!=Shape::cyl || ops[1].shape!=Shape::cyl) return {};
    auto profile=std::make_shared<Profile>();
    BRep b;
    if (!profile->make(ops,b.ignored)) return {};
    b.freeform=std::make_shared<Geometry>();
    profile->bound(b,names);
    b.freeform->compute=[profile](std::size_t bits) { return profile->flux(bits); };
    b.freeform->mesh=[profile](const BRep&) { return profile->mesh(); };
    return b;
}
} // namespace wkern::freeform
