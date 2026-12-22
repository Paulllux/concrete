// Merge separate or nested shells after proving that they do not touch.
#include "telprofiel.h"
#include "solids/merge_shells.h"
#include "solids/class_filter.h"
#include "solids/free.h"
#include "solids/coaxial.h"
#include "csg/csg.h"
#include "solids/cross_chart.h"
#include <algorithm>
#include <charconv>

namespace wkern::freeform {
namespace {
using namespace cross_face;
bool round(const Operation& b) { return b.shape==Shape::cone || b.shape==Shape::cyl; }
Q end(const Operation& b) { return b.shape==Shape::cyl ? b.radius:b.end_radius; }
Q largest(Q a,Q b) { return compare(a,b)>0 ? a:b; }
Q smallest(Q a,Q b) { return compare(a,b)<0 ? a:b; }

// Sphere and finite cone of revolution. In the meridian plane through the sphere center the nearest point lies
// on one of three segments. The axis itself is not part of the boundary.
enum class Position { unknown, loose, first_inner, second_inner };
Position sphere_axis(const Operation& sphere,const Operation& axis) {
    auto u=vector(sphere.corner)-vector(axis.corner),v=vector(axis.direction);
    auto h=in(u,v)/norm(v),rho=Q::root((in(u,u)-h*h).fraction());
    Q a=axis.radius,b=end(axis),H=axis.length,r2=kw(sphere.radius);
    if (compare(kw(h)+kw(rho+a),r2)<=0 && compare(kw(h-H)+kw(rho+b),r2)<=0)
        return Position::second_inner;
    auto l=kw(h)+kw(largest(0,rho-a)),t=kw(h-H)+kw(largest(0,rho-b));
    auto k=smallest(1,largest(0,(h*H+(rho-a)*(b-a))/(H*H+kw(b-a))));
    auto m=kw(h-k*H)+kw(rho-a-k*(b-a));
    if (compare(smallest(smallest(l,t),m),r2)<0) return Position::unknown;
    return h.sign()>0 && compare(h,H)<0 && compare((rho-a)*H,(b-a)*h)<0 ?
        Position::first_inner : Position::loose;
}

// Support value of a block or of the convex hull of the two end disks. The projection of a disk is a closed
// interval.
Q support(const Operation& b,const V& n) {
    auto d=in(vector(b.corner),n);
    if (b.shape==Shape::box) {
        for (int j=0;j<3;++j) if (n[j].sign()>0) d=d+n[j]*b.sizes[j];
        return d;
    }
    auto v=vector(b.direction);
    auto h=in(v,n)/norm(v),s=Q::root((in(n,n)-h*h).fraction());
    return d+largest(s*b.radius,s*end(b)+h*b.length);
}
bool contains(const Operation& a,const Operation& b) {
    if (a.shape==Shape::box) {
        for (int j=0;j<3;++j) {
            V n{}; n[j]=1;
            if (compare(support(b,n),Q(a.corner[j])+a.sizes[j])>=0 ||
                compare(-support(b,n*(-1)),a.corner[j])<=0) return false;
        }
        return true;
    }
    auto u=vector(a.direction);
    u=u*(Q(1)/norm(u));
    auto past=[&](V p,Q r,Q flat_pattern) {
        auto d=p-vector(a.corner);
        auto h=in(u,d);
        Q H=a.length;
        if (compare(h,flat_pattern)<=0 || compare(h+flat_pattern,H)>=0) return false;
        auto k=(end(a)-a.radius)/H;
        auto space=a.radius+h*k-absq(k)*flat_pattern-r;
        return space.sign()>0 && compare(in(d,d)-h*h,kw(space))<0;
    };
    if (b.shape==Shape::box) {
        for (int j=0;j<8;++j) {
            auto p=vector(b.corner);
            for (int k=0;k<3;++k) if (j&(1<<k)) p[k]=p[k]+b.sizes[k];
            if (!past(p,0,0)) return false;
        }
        return true;
    }
    auto p=vector(b.corner),v=vector(b.direction);
    v=v*(Q(1)/norm(v));
    auto s=Q::root((1-kw(in(u,v))).fraction());
    return past(p,b.radius,s*b.radius) && past(p-v*(-Q(b.length)),end(b),s*end(b));
}
Position pairing(const Operation& a,const Operation& b) {
    if (a.shape==Shape::sphere && round(b)) return sphere_axis(a,b);
    if (b.shape==Shape::sphere && round(a)) {
        auto x=sphere_axis(b,a);
        if (x==Position::first_inner) return Position::second_inner;
        if (x==Position::second_inner) return Position::first_inner;
        return x;
    }
    if ((a.shape!=Shape::box && !round(a)) || (b.shape!=Shape::box && !round(b))) return Position::unknown;
    std::vector<V> directions{{1,0,0},{0,1,0},{0,0,1}};
    if (round(a)) directions.push_back(vector(a.direction));
    if (round(b)) directions.push_back(vector(b.direction));
    if (round(a) && round(b)) directions.push_back(out(vector(a.direction),vector(b.direction)));
    for (auto& n:directions) for (int j:{-1,1})
        if ((support(a,n*j)+support(b,n*(-j))).sign()<0) return Position::loose;
    if (contains(a,b)) return Position::second_inner;
    if (contains(b,a)) return Position::first_inner;
    return Position::unknown;
}
// -1 entirely in material, +1 entirely outside, 0 undecided.
int category_exact(const Operation& b,Point p,Coord r) {
    auto u=vector(p)-vector(b.corner);
    if (b.shape==Shape::box) {
        bool inner=true;
        Q d2;
        for (int j=0;j<3;++j) {
            Q low=u[j],high=Q(b.sizes[j])-u[j];
            if (compare(low,r)<=0 || compare(high,r)<=0) inner=false;
            if (low.sign()<0) d2=d2+kw(low);
            if (high.sign()<0) d2=d2+kw(high);
        }
        return inner ? -1:compare(d2,kw(r))>0 ? 1:0;
    }
    if (b.shape==Shape::sphere) {
        auto d2=in(u,u);
        if (compare(d2,kw(Q(b.radius)+r))>0) return 1;
        return b.radius>r && compare(d2,kw(Q(b.radius)-r))<0 ? -1:0;
    }
    if (b.shape==Shape::cyl || b.shape==Shape::cone) {
        auto a=vector(b.direction);
        Q h=in(a,u)/norm(a),d2=in(u,u)-h*h;
        if (compare(h,-Q(r))<0 || compare(h,Q(b.length)+r)>0) return 1;
        if (compare(d2,kw(Q(std::max(b.radius,b.end_radius))+r))>0) return 1;
        Q small=b.shape==Shape::cyl ? b.radius:std::min(b.radius,b.end_radius);
        if (compare(h,r)>0 && compare(h,Q(b.length)-r)<0 &&
            compare(small,r)>0 && compare(d2,kw(small-r))<0) return -1;
        return 0;
    }
    return sphere_region(b,p,r);
}

int category(const Operation& b,Point p,Coord r) {
    if (b.shape==Shape::sphere || round(b)) {
        auto fast=sphere_category(b,p,r);
        if (fast.sign!=2) {
            WK_EXACT(fast.sign,category_exact(b,p,r));
            if (fast.integer) WK_COUNT(pairing,integer_double); else WK_COUNT(pairing,semi);
            return fast.sign;
        }
        WK_COUNT(pairing,integer);
    }
    return category_exact(b,p,r);
}

int mold_region(std::vector<Operation> ops,Point p,Coord r) {
    for (auto& b:ops) {
        b.general=false;
        if (b.unit!=1 || b.kind==OpKind::cut || b.kind==OpKind::fillet_all ||
            b.shape==Shape::sphere || b.shape==Shape::cone || b.shape==Shape::torus || b.shape==Shape::rev)
            return 0;
        if (b.shape==Shape::cyl && b.sizes[b.axis]!=b.length) return 0;
    }
    std::vector<Id> source;
    std::vector<Ignored> ignored;
    auto model=mold::model_of(ops,source,ignored,false);
    std::vector<int> flank;
    for (auto& support:model.surfaces) {
        auto& d=support.d;
        int sign=0;
        if (d.axis==4) {
            auto n=vector(d.normal);
            auto t=in(n,vector(p))-d.level;
            if (compare(t*t,in(n,n)*r*r)>0) sign=t.sign();
        } else if (d.axis>=5 && d.axis<=7) {
            auto a=d.axis-5;
            auto t=kw(Q(p[(a+1)%3])-d.circle.x)+kw(Q(p[(a+2)%3])-d.circle.z);
            if (compare(t,kw(Q(d.circle.r)+r))>0) sign=1;
            if (d.circle.r>r && compare(t,kw(Q(d.circle.r)-r))<0) sign=-1;
        }
        flank.push_back(sign);
    }
    for (auto it=model.parts.rbegin();it!=model.parts.rend();++it) {
        bool outer=false,unknown=false;
        for (auto e:it->requirements) {
            outer|=flank[e.i]==-e.sign;
            unknown|=!flank[e.i];
        }
        if (!outer) return unknown ? 0:it->fills ? -1:1;
    }
    return 1;
}

int material(const std::vector<Operation>& ops,Point p,Coord r) {
    for (auto& b:ops)
        if (b.kind==OpKind::fillet || b.kind==OpKind::chamfer || b.shape==Shape::prism)
            return mold_region(ops,p,r);
    int m=1;
    for (auto& b:ops) {
        if (b.kind==OpKind::fillet_all) return 0;
        auto t=category(b,p,r);
        if (b.kind==OpKind::min) m=std::max(m,-t);
        else if (b.kind==OpKind::cut) m=std::max(m,t);
        else m=std::min(m,t);
    }
    return m;
}

}

// Do not share mutable shell data between the original and the sum. Keep the two exact local charts, also if
// both have their own algebraic axis norm and another scale.
BRep add_shells(BRep a,BRep b,bool cavity) {
    auto ga=a.freeform,gb=b.freeform;
    if (ga->cut_bound || gb->cut_bound) throw Unsupported("compound cut boundary");
    if (ga->meridian || gb->meridian || ga->torus_halves!=Point{} || gb->torus_halves!=Point{} ||
        ga->bend!=Point{} || gb->bend!=Point{} || ga->ring_section || gb->ring_section)
        throw Unsupported("compound torus chart");
    auto g=std::make_shared<Geometry>(*ga);
    g->compute=[ga,gb,cavity](std::size_t p) {
        auto x=ga->compute(p),y=gb->compute(p);
        return cavity ? x-y:x+y;
    };
    g->mesh=[a,b,cavity](const BRep&) {
        Mesh x,y;
        if (!a.faces.empty()) x=a.freeform->mesh(a);
        if (!b.faces.empty()) y=b.freeform->mesh(b);
        auto n=Id(x.samples.size());
        x.samples.insert(x.samples.end(),y.samples.begin(),y.samples.end());
        for (auto t:y.triangles) {
            for (auto& i:t) i+=n;
            if (cavity) std::swap(t[1],t[2]);
            x.triangles.push_back(t);
        }
        return x;
    };
    a.freeform=g;
    Id d=Id(g->surfaces.size()),c=Id(g->curves.size()),p=Id(g->knots.size());
    Id v=Id(a.faces.size()),s=Id(a.shells.size()),r=Id(a.edges.size());
    Id h=Id(a.half_edges.size()),l=Id(a.loops.size());
    g->charts.push_back({d,p,gb->origin,gb->axis,gb->size,gb->translation});
    for (auto k:gb->charts) {
        k.surface+=d; k.node+=p; g->charts.push_back(k);
    }
    g->surfaces.insert(g->surfaces.end(),gb->surfaces.begin(),gb->surfaces.end());
    g->curves.insert(g->curves.end(),gb->curves.begin(),gb->curves.end());
    g->knots.insert(g->knots.end(),gb->knots.begin(),gb->knots.end());
    for (auto& [i,k]:gb->radians) g->radians.emplace(i+d,k);
    for (auto& [i,k]:gb->caps) {
        EndCap e{k.axis,k.height,{},k.extra,k.axis_parameter,k.center};
        for (auto& [j,q]:k.local) e.local.emplace(j+p,q);
        g->caps.emplace(i+d,std::move(e));
    }
    for (auto e:b.edges) {
        e.a+=p; e.b+=p; e.forward+=h; e.back+=h;
        if (e.curve.definition!=none) e.curve.definition+=c;
        a.edges.push_back(e);
    }
    auto& row=b.half_edges;
    a.half_edges.resize(h+row.size());
    for (Id j=0;j<row.size();++j) {
        auto& e=row[j];
        if (!cavity) a.half_edges[h+j]={e.begin+p,e.next+h,e.opposite+h,e.loop+l,e.edge+r};
        else {
            auto k=row[e.next].opposite;
            a.half_edges[h+k]={row[k].begin+p,e.opposite+h,e.next+h,e.loop+l,row[k].edge+r};
        }
    }
    for (auto t:b.loops)
        a.loops.push_back({h+(cavity ? row[t.begin].opposite:t.begin),t.face+v});
    for (auto t:b.faces) {
        for (auto& i:t.loops) i+=l;
        if (cavity) t.sense=-t.sense;
        t.shell+=s; t.surface.definition+=d;
        a.faces.push_back(t);
    }
    for (auto t:b.shells) {
        for (auto& i:t.faces) i+=v;
        t.cavity^=cavity;
        a.shells.push_back(t);
    }
    return a;
}

std::optional<BRep> together(const std::vector<Operation>& ops) {
    if (ops.size()<2) return {};
    auto b=ops.back();
    if (b.kind!=OpKind::cut && b.kind!=OpKind::min && b.kind!=OpKind::plus) return {};
    if (ops.size()==2) {
        auto location=pairing(ops.front(),b);
        if (location!=Position::unknown) {
            auto op=b.kind;
            b.kind=OpKind::base;
            auto first=[&] { return freeform::build({ops.front()}); };
            auto second=[&] { return freeform::build({b}); };
            if (location==Position::loose) {
                if (op==OpKind::plus) return add_shells(first(),second(),false);
                if (op==OpKind::min) return first();
            } else if (location==Position::first_inner) {
                if (op!=OpKind::min) return op==OpKind::cut ? first():second();
            } else {
                if (op==OpKind::min) return add_shells(first(),second(),true);
                return op==OpKind::cut ? second():first();
            }
            BRep empty;
            empty.freeform=std::make_shared<Geometry>();
            empty.freeform->compute=[](std::size_t){return G{};};
            return empty;
        }
    }
    Coord r=b.radius;
    if (b.shape==Shape::cone || b.shape==Shape::cyl) {
        // A bounding sphere suffices to prove full containment or separation, also with slanted axes.
        Z t=std::max(b.radius,b.end_radius);
        Z a=t*t+Z(b.length)*b.length;
        auto n=a.root_floor();
        if (compare(n*n,a)) n+=1;
        auto text=n.text();
        if (std::from_chars(text.data(),text.data()+text.size(),r).ec!=std::errc{}) return {};
    } else if (b.shape!=Shape::sphere) return {};
    std::vector<Operation> part(ops.begin(),ops.end()-1);
    auto m=material(part,b.corner,r);
    if (!m) return {};
    const auto op=b.kind;
    b.kind=OpKind::base;
    if (op==OpKind::cut) {
        if (m<0) return freeform::build({b});
        BRep empty;
        empty.freeform=std::make_shared<Geometry>();
        empty.freeform->compute=[](std::size_t){return G{};};
        return empty;
    }
    auto a=freeform::build(part);
    if ((op==OpKind::min)==(m>0)) return a;
    return add_shells(std::move(a),freeform::build({b}),m<0);
}
}
