// Fillet or chamfer selected round edges on the circular edges of coaxial solids.
#include "solids/ring_edge.h"
#include "csg/csg.h"
#include "solids/free.h"
#include "solids/takeover.h"
#include "flux.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
namespace t=::revolution;
namespace i=algebra::volume;
using Z=BigInt;
using Row=std::vector<Id>;
constexpr Coord limit=1000000000; // local mold in µm

struct ChoiceRing {
    Id op,index;
    int k;
    Circle c;
    Coord h,d;
};

// A closed edge is selected by the two corners of its bounding box. All numbers of the geometry are on the µm
// grid.
std::optional<ChoiceRing> choice(const Operation& b,Id op,Id index) {
    auto [a,e]=b.edges[index];
    if (b.scale!=1 && b.scale!=1000) throw std::invalid_argument("scale of edge choice");
    for (int j=0;j<3;++j) {
        if (a[j]>e[j]) std::swap(a[j],e[j]);
        if (a[j]<-limit*b.scale || e[j]>limit*b.scale || a[j]%b.scale || e[j]%b.scale)
            return {};
        a[j]/=b.scale;
        e[j]/=b.scale;
    }
    for (int k=0;k<3;++k) if (a[k]==e[k]) {
        const int u=(k+1)%3,v=(k+2)%3;
        const Coord w=e[u]-a[u];
        if (w!=e[v]-a[v] || !w || w%2) continue;
        return ChoiceRing{op,index,k,{a[u]+w/2,a[v]+w/2,w/2},a[k],b.radius};
    }
    return {};
}

Point unit(int k) { Point n{}; n[k]=1; return n; }

struct Ring {
    ChoiceRing choice;
    Id face_loop,lateral_loop;
    int direction,sense;
    Coord R;
    Point middle;
    Id face_point=none,lateral_point=none;
    t::Slice face_edge,lateral_edge;

    t::Torus torus() const { return {middle,unit(choice.k),R,choice.d}; }
};

std::optional<Ring> find(const BRep& b,const ChoiceRing& a) {
    const auto& hh=b.half_edges;
    for (Id l=0;l<b.loops.size();++l) {
        const auto& face=b.faces[b.loops[l].face];
        if (face.surface.axis!=4 || face.surface.normal!=unit(a.k) || face.surface.level!=a.h)
            continue;
        const Id start=b.loops[l].begin;
        const Id opposite=hh[hh[start].opposite].loop;
        const auto& lateral=b.faces[b.loops[opposite].face];
        if (lateral.surface.axis!=5+a.k || !(lateral.surface.circle==a.c)) continue;
        int p=0;
        Id h=start;
        do {
            const auto& r=b.edges[hh[h].edge];
            const int s=(r.forward==h ? 1:-1)*r.curve.sense;
            if (r.curve.axis!=5+a.k || !(r.curve.circle==a.c) || (p && s!=p) ||
                hh[hh[hh[h].next].opposite].next!=hh[h].opposite) break;
            p=s;
            h=hh[h].next;
        } while (h!=start);
        if (!p || h!=start) continue;
        // The arc on the face runs in sense p around the positive axis. At a convex corner we pull inward along
        // both normals.
        const auto sense=face.sense*lateral.sense*p;
        const Coord R=a.c.r-sense*lateral.sense*a.d;
        Point m{};
        m[a.k]=a.h-sense*face.sense*a.d;
        m[(a.k+1)%3]=a.c.x;
        m[(a.k+2)%3]=a.c.z;
        if (R<=a.d) throw Unsupported("fillet requires a ring torus");
        return Ring{a,l,opposite,p,sense,R,m};
    }
    return {};
}

Z kw(Coord n) { return Z(n)*n; }

// In the meridian plane the fillet lies entirely in the square between the old corner and the center of the
// rolling circle.
mold::Box cell(const Ring& a) {
    const int k=a.choice.k;
    const auto r=std::max(a.R,a.choice.c.r);
    mold::Box b{a.middle,a.middle};
    for (int j=0;j<3;++j) {
        if (j==k) {
            b.a[j]=std::min(b.a[j],a.choice.h);
            b.b[j]=std::max(b.b[j],a.choice.h);
        } else {
            b.a[j]-=r;
            b.b[j]+=r;
        }
    }
    return b;
}

bool separated(const Ring& a,const Circle& b,Coord radius) {
    const auto [l,h]=std::minmax(a.R,a.choice.c.r);
    const auto [u,v]=std::minmax(radius,b.r);
    const auto d2=kw(a.choice.c.x-b.x)+kw(a.choice.c.z-b.z);
    return compare(d2,kw(h+v))>0 || (l>v && compare(d2,kw(l-v))<0) ||
           (u>h && compare(d2,kw(u-h))<0);
}

void verify(const mold::Model& m,const Ring& a,const std::vector<Ring>& previous) {
    const int k=a.choice.k;
    for (const auto& s:m.surfaces) {
        const auto& d=s.d;
        auto part=cell(a);
        if (!part.cut(s.box)) continue;
        if (d.axis==4 && d.normal==unit(k) && d.level==a.choice.h) continue;
        if (d.axis==5+k && (d.circle==a.choice.c || separated(a,d.circle,d.circle.r))) continue;
        Z inner,outer;
        for (int j=0;j<3;++j) if (j!=k) {
            auto l=part.a[j]-a.middle[j],h=part.b[j]-a.middle[j];
            inner+=kw(l>0?l:h<0?h:0);
            outer+=kw(std::max(-l,h));
        }
        if (compare(inner,kw(std::max(a.R,a.choice.c.r)))>0 ||
            compare(outer,kw(std::min(a.R,a.choice.c.r)))<0) continue;
        throw Unsupported("not enough free space for the round edge");
    }
    for (const auto& b:previous) {
        if (!cell(a).cut(cell(b))) continue;
        if (b.choice.k==k && separated(a,b.choice.c,b.R)) continue;
        throw Unsupported("overlapping fillets");
    }
}

// The old loops run over the same circle, in opposite sense. Shift one radially and the other axially. Their
// opposite edges become the two closed touch loops on the torus.
void split(BRep& b,Ring& a,Id ordinal) {
    auto& h=b.half_edges;
    const int k=a.choice.k;
    const Id previous=b.loops[a.lateral_loop].face;
    const Id f=Id(b.faces.size()),l=Id(b.loops.size()),s=b.faces[previous].shell;
    Surface d{-1,0};
    d.definition=ordinal;
    b.faces.push_back({d,a.sense,s,{a.lateral_loop,l}});
    b.shells[s].faces.push_back(f);
    const Id begin=b.loops[a.face_loop].begin;
    b.loops[a.lateral_loop].face=f;
    auto& row=b.faces[previous].loops;
    std::replace(row.begin(),row.end(),a.lateral_loop,l+1);
    const auto start=Id(h.size());
    b.loops.push_back({start,f});
    b.loops.push_back({start+1,previous});
    a.face_point=h[begin].begin;
    a.lateral_point=Id(b.exact.size());
    Id j=begin;
    do {
        const auto p=h[j].begin;
        auto q=b.exact[p];
        q[k]=a.middle[k];
        b.exact.push_back(q);
        for (int u=0;u<3;++u) if (u!=k) {
            auto& x=b.exact[p][u];
            const Coord r=a.choice.c.r;
            x=Surd(x.a*a.R+x.d*a.middle[u]*(r-a.R),x.b*a.R,x.c,x.d*r);
        }
        j=h[j].next;
    } while (j!=begin);
    const auto count=Id(b.exact.size())-a.lateral_point;
    for (Id i0=0;i0<count;++i0) {
        const Id p=a.lateral_point+i0,q=a.lateral_point+(i0+1)%count;
        auto& arc=b.edges[h[j].edge].curve;
        auto copy=arc;
        arc.circle.r=a.R;
        copy.sense=a.direction;
        copy.face.level=a.middle[k];
        const Id e=Id(b.edges.size()),u=Id(h.size());
        b.edges.push_back({p,q,u,u+1,copy});
        h.push_back({p,start+2*((i0+1)%count),u+1,l,e});
        h.push_back({q,start+2*((i0+count-1)%count)+1,u,l+1,e});
        j=h[j].next;
    }
    const auto torus=a.torus();
    a.face_edge=t::cut(torus,algebra::face(torus.axis,a.choice.h));
    a.lateral_edge=t::cut(torus,algebra::cylinder(a.middle,torus.axis,a.choice.c.r));
    for (auto r:{&a.face_edge,&a.lateral_edge})
        if (r->type!=t::Type::tangent_circle || r->pieces.size()!=1 || !r->pieces.front().closed)
            throw std::logic_error("incomplete touch circle on torus");
}

i::Bounds sum(const BRep& b,const std::vector<Ring>& rings,std::size_t bits) {
    const auto [l,h]=detail::mold_bounds(b,bits);
    i::Bounds out{l.numerator,h.numerator,l.denominator/1000000000};
    Z factor;
    for (const auto& a:rings) {
        t::Edges edge;
        const int p=a.direction*a.sense;
        for (auto& arc:a.lateral_edge.arcs) edge.push_back({&arc,p});
        for (auto& arc:a.face_edge.arcs) edge.push_back({&arc,-p});
        out=out+t::flux(a.torus(),edge,bits)*a.sense;
        // The planar antiderivative of mold bounds immediately counts 2πr²z/3 per circle for the adjacent
        // cylinder. Move only that term to the actual touch circle of the trimmed lateral.
        factor+=(kw(a.choice.c.r)*a.middle[a.choice.k]-kw(a.R)*a.choice.h)*a.direction;
    }
    return out+i::cylinder(1,1,bits)*(2*factor)/3;
}

// After triangulating plane and cylinder an open trim loop is recognizable by the missing opposite side. Use
// its existing indices, also with unequal angle steps on the two circles.
Mesh mesh(const BRep& bound,const std::vector<Ring>& rings) {
    auto b=bound;
    for (auto& f:b.faces) if (f.surface.axis<0) f.loops.clear();
    auto n=mold_mesh(b);
    std::set<std::pair<Id,Id>> open;
    for (const auto& d:n.triangles) for (int j=0;j<3;++j) {
        const Id a=d[j],e=d[(j+1)%3];
        if (!open.erase({e,a}) && !open.emplace(a,e).second)
            throw std::logic_error("duplicate side at filleted edge");
    }
    std::map<Id,Id> next;
    for (auto [a,e]:open)
        if (!next.emplace(a,e).second) throw std::logic_error("branched touch circle");
    auto loop=[&](Id p) {
        Row row;
        Id j=p;
        do {
            row.push_back(j);
            const Id q=next.at(j);
            next.erase(j);
            j=q;
        } while (j!=p);
        return row;
    };
    const double pi=pi_d;
    for (const auto& a:rings) {
        const int k=a.choice.k,u=(k+1)%3,v=(k+2)%3;
        const double x=double(a.middle[u]),y=double(a.middle[v]);
        const auto face=loop(a.face_point);
        auto lateral=loop(a.lateral_point);
        std::reverse(lateral.begin()+1,lateral.end());
        auto angle=[&](Id j) {
            const auto& p=n.samples[j];
            return a.direction*dmath::atan2(p[v]-y,p[u]-x);
        };
        const double zero=angle(face.front());
        auto bound_angle=[&](const Row& row,std::size_t j) {
            if (j>row.size()) return 3*pi;
            if (j==row.size()) return 2*pi;
            const auto w=angle(row[j])-zero;
            return w<0?w+2*pi:w;
        };
        auto connect=[&](const Row& from,const Row& until) {
            for (std::size_t i0=0,j=0;i0<from.size() || j<until.size();) {
                Id p=from[i0%from.size()],q=until[j%until.size()];
                if (bound_angle(from,i0+1)<=bound_angle(until,j+1))
                    n.triangles.push_back({p,from[(++i0)%from.size()],q});
                else n.triangles.push_back({p,until[(++j)%until.size()],q});
            }
        };
        const Row& base=face.size()>lateral.size()?face:lateral;
        const Id count=std::max(Id(4),Id(std::ceil(pi*std::sqrt(double(a.choice.d))/160)));
        auto previous=lateral;
        for (Id j=1;j<count;++j) {
            const double w=j*pi/(2*count);
            const double r=double(a.R)+double(a.choice.c.r-a.R)*dmath::cos(w);
            const double z=double(a.middle[k])+double(a.choice.h-a.middle[k])*dmath::sin(w);
            Row t_now;
            t_now.reserve(base.size());
            for (Id i0:base) {
                const double t0=angle(i0)*a.direction;
                t_now.push_back(Id(n.samples.size()));
                auto& p=n.samples.emplace_back();
                p[k]=z; p[u]=x+r*dmath::cos(t0); p[v]=y+r*dmath::sin(t0);
            }
            connect(previous,t_now);
            previous=std::move(t_now);
        }
        connect(previous,face);
    }
    if (!next.empty()) throw std::logic_error("unprocessed edge in torus mesh");
    return n;
}
} // namespace

std::optional<BRep> ring_edge(const std::vector<Operation>& ops,Names* names) {
    if (ops.empty() || ops[0].kind!=OpKind::base) return {};
    if (auto b=roll_edge(ops,names)) return b;
    auto begin=Id(ops.size());
    while (begin && ops[begin-1].kind==OpKind::fillet && ops[begin-1].choice==Choice::edges)
        --begin;
    if (!begin || begin==ops.size()) return {};
    std::vector<ChoiceRing> chosen;
    for (Id i0=begin;i0<ops.size();++i0) {
        for (Id j=0;j<ops[i0].edges.size();++j)
            if (auto q=choice(ops[i0],i0,j)) chosen.push_back(*q);
    }
    if (chosen.empty()) return {};

    auto local=ops;
    bool cylinder=false;
    for (auto& op:local) {
        if (op.rotation || op.axis_placement || op.unit!=1 || op.kind==OpKind::cut ||
            op.kind==OpKind::fillet_all) return {};
        op.general=false;
        if (op.kind==OpKind::fillet || op.kind==OpKind::chamfer) continue;
        if (op.shape==Shape::box && !op.radius) continue;
        if (op.shape!=Shape::cyl && op.shape!=Shape::box) return {};
        cylinder=true;
        if (op.direction==Point{}) continue;
        int k=0;
        while (k<3 && !op.direction[k]) ++k;
        if (k==3 || op.direction[(k+1)%3] || op.direction[(k+2)%3]) return {};
        if (op.length<=0 || op.length>limit || op.corner[k]<-limit || op.corner[k]>limit)
            throw Unsupported("cylinder outside local range");
        op.axis=k;
        op.sizes[k]=op.length;
        if (op.direction[k]<0) op.corner[k]-=op.length;
    }
    if (!cylinder) return {};

    // Keep the original index also for a mixed selection of straight and round edges. Freeze all loops before
    // clipping.
    std::vector<Row> positions(local.size()-begin);
    for (Id i0=begin;i0<local.size();++i0) {
        auto& b=local[i0];
        auto& pos=positions[i0-begin];
        for (Id j=0;j<b.edges.size();++j) if (!choice(b,i0,j)) {
            b.edges[pos.size()]=b.edges[j];
            pos.push_back(j);
        }
        b.edges.resize(pos.size());
    }
    std::vector<Ignored> missed;
    Row sources;
    const auto model=mold::model_of(local,sources,missed,names!=nullptr);
    for (auto& g:missed)
        if (g.operation>=begin) g.index=positions[g.operation-begin].at(g.index);
    mold::Makers makers;
    auto b=mold::connect(model,mold::slices(model,names?&makers:nullptr));
    std::vector<Ring> rings;
    for (const auto& q:chosen) {
        if (q.d<=0 || q.d>limit) throw std::invalid_argument("invalid radius of fillet");
        auto a=find(b,q);
        if (!a) {
            missed.push_back({q.op,q.index,"not a complete round corner edge"});
            continue;
        }
        auto it=std::find_if(rings.begin(),rings.end(),[&](const auto& r){return r.face_loop==a->face_loop;});
        if (it!=rings.end()) {
            if (it->choice.op!=q.op) missed.push_back({q.op,q.index,"edge already filleted"});
            continue;
        }
        if (b.place) throw Unsupported("contact on the boundary before the fillet");
        verify(model,*a,rings);
        rings.push_back(std::move(*a));
    }
    if (rings.empty()) return {};
    if (names) mold::label(model,local,sources,b,*names,&makers);
    b.ignored=std::move(missed);
    std::vector<algebra::Surface> surfaces;
    for (auto& a:rings) {
        split(b,a,Id(surfaces.size()));
        surfaces.push_back(algebra::torus(a.middle,unit(a.choice.k),a.R,a.choice.d));
        if (names) names->faces.push_back(std::to_string(a.choice.op)+":afrond:torus");
    }
    if (names) mold::label_edges(b,b.exact,*names);
    BRep out;
    out.freeform=std::make_shared<Geometry>();
    adopt_bound(out,b,surfaces);
    const auto source=std::make_shared<const BRep>(std::move(b));
    const auto row=std::make_shared<const std::vector<Ring>>(std::move(rings));
    out.freeform->compute=[source,row](std::size_t bits) { return sum(*source,*row,bits); };
    out.freeform->mesh=[source,row](const BRep&) { return mesh(*source,*row); };
    return out;
}
} // namespace wkern::freeform
