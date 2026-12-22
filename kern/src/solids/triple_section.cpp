// Intersection of three cylinders with eight triple intersections: exact B-rep, volume and mesh.
#include "solids/triple_section.h"
#include "solids/cross_chart.h"
#include "solids/arc_flux.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using namespace cross_face;
using I=i::Three;
using B=algebra::Fraction;
using Cell=std::array<std::array<B,2>,3>;

I cross_product(const Point& u,const Point& v) {
    I w;
    for (int j=0;j<3;++j) {
        auto k=(j+1)%3,l=(j+2)%3;
        w[j]=Z(u[k])*v[l]-Z(u[l])*v[k];
    }
    return w;
}
Z dot(const Point& u,const Point& v) { return Z(u[0])*v[0]+Z(u[1])*v[1]+Z(u[2])*v[2]; }
I transverse(const Point& u,const Point& v) {
    auto n=dot(v,v),c=dot(u,v);
    I w;
    for (int j=0;j<3;++j) w[j]=n*u[j]-c*v[j];
    return w;
}

// Directed integer lower and upper bound of a linear form, divided by 2^bits. The interval of the point in
// space is kept.
G projection(const Cell& cell,const I& w,const Point& p,int bits) {
    Z l,h,n=Z(1).shift(bits);
    for (int j=0;j<3;++j) {
        auto& v=cell[j];
        int i=w[j].sign()<0;
        l+=((v[i].t-v[i].n*p[j])*w[j]*n).part_floor(v[i].n);
        h-=((v[1-i].n*p[j]-v[1-i].t)*w[j]*n).part_floor(v[1-i].n);
    }
    return {l,h,n};
}
int flank(const G& t) { return t.low.sign()>0 ? 1:t.high.sign()<0 ? -1:0; }

struct Arc {
    Id i,j,l,r; // surfaces and nodes with x(l) < x(r)
    int sy,sz,zero0,zero1;
};
struct Graph {
    std::array<Base,3> axes;
    std::array<algebra::Surface,3> d;
    std::vector<Arc> arcs;
    std::vector<int> direction; // angle sense per half-edge
};

void branches(Geometry& g,Graph& t,Id i) {
    const Id j=(i+1)%3,k=(i+2)%3;
    auto& a=t.d[i]; auto& b=t.d[j];
    auto& f=t.axes[i];
    auto u=transverse(a.axis,b.axis),v=transverse(b.axis,a.axis),w=cross_product(a.axis,b.axis);
    struct Bound { int sy,sz; G x; Id id; };
    std::vector<Bound> row;
    for (int bits=64;;bits*=2) {
        row.clear();
        // A triple intersection at a turning point needs merging of two branches. Continue only once all eight
        // open branch positions are proven.
        if (bits>2048) throw Unsupported("triple intersection on branch bound");
        for (Id h=0;h<8;++h) {
            auto cell=g.knots[h].enclose(bits);
            int sy=flank(projection(cell,u,b.p,bits)),sz=flank(projection(cell,v,a.p,bits));
            if (!sy || !sz) break;
            row.push_back({sy,sz,projection(cell,w,a.p,bits),h});
        }
        if (row.size()!=8) continue;
        std::stable_sort(row.begin(),row.end(),[](auto& l,auto& r){return compare(l.x.low,r.x.low)<0;});
        bool freeform=true;
        for (int m=0;m<8;++m) for (int n=0;n<m;++n)
            if (row[n].sy==row[m].sy && row[n].sz==row[m].sz &&
                compare(row[n].x.high,row[m].x.low)>=0) freeform=false;
        if (freeform) break;
    }
    Id curve=Id(g.curves.size());
    g.curves.emplace_back(a,b);
    auto l=-f.R,r=f.R;
    if (compare(l,f.d-f.r)<0) l=f.d-f.r;
    if (compare(r,f.d+f.r)>0) r=f.d+f.r;
    struct End { Id id=none; int zero=0; bool inner=false; };
    std::map<std::array<int,3>,End> bounds;
    auto end=[&](int flank,int sy,int sz) {
        const Q x=flank ? r:l;
        auto y2=f.B(x),z2=f.A(x);
        const int zero=(!y2.sign())+2*(!z2.sign());
        if (zero!=1 && zero!=2) throw Unsupported("duplicate branch bound of triple intersection");
        auto key=std::array<int,3>{flank,zero==1 ? 0:sy,zero==2 ? 0:sz};
        if (bounds.count(key)) return bounds.at(key);
        V p=f.o-f.ex*(-x);
        auto m=zero==1 ? f.ez*sz:f.ey*sy;
        auto rad=zero==1 ? z2:y2;
        auto axis=vector(t.d[k].axis);
        auto u0=out(p-vector(t.d[k].p),axis),v0=out(m,axis);
        auto l0=in(u0,u0)+rad*in(v0,v0)-kw(Q(t.d[k].r))*in(axis,axis);
        auto l1=2*in(u0,v0);
        int sign=l0.sign();
        if (!sign) sign=l1.sign();
        else if (l1.sign()==-sign) sign*=compare(kw(l0),rad*kw(l1));
        if (!sign) throw Unsupported("triple intersection at turning point");
        End e{none,zero,sign<0};
        if (e.inner) {
            e.id=Id(g.knots.size());
            g.knots.push_back(radical_point(p,m,rad));
        }
        bounds.emplace(key,e);
        return e;
    };
    for (int sy:{-1,1}) for (int sz:{-1,1}) {
        auto p=end(0,sy,sz);
        auto append=[&](End q) {
            if (p.inner) {
                if (q.id==none || p.id==none) throw std::logic_error("no change node");
                t.arcs.push_back({curve,j,p.id,q.id,sy,sz,p.zero,q.zero});
            }
            p=q;
        };
        // Eight different isolated points reach the degree bound 2·2·2. Each has multiplicity one, so the sign
        // changes.
        for (auto& m:row) if (sy==m.sy && sz==m.sz) append({m.id,0,!p.inner});
        auto q=end(1,sy,sz);
        if (p.inner!=q.inner) throw std::logic_error("unequal branch parity");
        append(q);
    }
}

void loops(BRep& b,Graph& graph) {
    auto& h=b.half_edges;
    std::array<std::map<Id,Id>,3> begin;
    for (auto& e:graph.arcs) {
        Id r=Id(b.edges.size()),i=Id(h.size());
        Curve c{-1}; c.definition=e.i;
        // (nA × nB)·w has sign -sy sz. Along the chosen direction the angle increases with sign -sy on A, and
        // -sz on B.
        Id p=e.l,q=e.r;
        if (e.sy==e.sz) std::swap(p,q);
        b.edges.push_back({p,q,i,i+1,c});
        h.push_back({p,none,i+1,none,r});
        h.push_back({q,none,i,none,r});
        graph.direction.push_back(-e.sy); graph.direction.push_back(-e.sz);
        if (!begin[e.i].emplace(p,i).second || !begin[e.j].emplace(q,i+1).second)
            throw Unsupported("duplicate outgoing arc");
    }
    b.shells.emplace_back();
    for (Id i=0;i<3;++i) {
        Id bands[2]{none,none};
        auto face=[&](std::vector<Id> row) {
            auto id=Id(b.faces.size());
            Surface d{-1,0}; d.definition=i;
            b.shells[0].faces.push_back(id);
            for (auto l:row) b.loops[l].face=id;
            b.faces.push_back({d,1,0,std::move(row)});
        };
        for (auto [p,j]:begin[i]) {
            if (h[j].loop!=none) continue;
            Id l=Id(b.loops.size()),a=j;
            int swaps=0;
            do {
                if (h[a].loop!=none) throw std::logic_error("duplicate half-edge");
                auto next=begin[i].at(h[h[a].opposite].begin);
                swaps+=graph.direction[a]!=graph.direction[next];
                h[a].next=next;
                h[a].loop=l;
                a=next;
            } while (a!=j);
            b.loops.push_back({j,none});
            if (swaps==2) face({l});
            else if (!swaps && bands[graph.direction[j]<0]==none) bands[graph.direction[j]<0]=l;
            else throw Unsupported("non-monotone cylinder loop");
        }
        if (bands[0]!=none || bands[1]!=none) {
            if (bands[0]==none || bands[1]==none) throw std::logic_error("open cylinder band");
            face({bands[0],bands[1]});
        }
    }
}

G height(const Cell& cell,const I& w,const Point& p,int bits) {
    auto h=projection(cell,w,p,bits);
    Z n=w[0]*w[0]+w[1]*w[1]+w[2]*w[2];
    auto d=n.shift(2*bits).root_floor();
    Z l=(h.low*h.denominator).part_floor(h.low.sign()<0 ? d:d+1);
    Z r=-((-h.high*h.denominator).part_floor(h.high.sign()>0 ? d:d+1));
    return {l,r,h.denominator};
}
G contribution(const Graph& t,const std::vector<algebra::Point>& knots,std::size_t bits) {
    int p=int(bits)+64;
    std::vector<Cell> v;
    for (auto& k:knots) v.push_back(k.enclose(p));
    G sum;
    for (auto& e:t.arcs) {
        auto& a=t.d[e.i]; auto& b=t.d[e.j];
        auto w=cross_product(a.axis,b.axis);
        auto l=height(v[e.l],w,a.p,p),r=height(v[e.r],w,a.p,p);
        sum=sum+arc_flux(a,b,e.sy,e.sz,l,r,e.zero0,e.zero1,bits);
    }
    return sum;
}

Mesh mesh(const BRep& b,const Graph& t) {
    auto& h=b.half_edges;
    Mesh n;
    auto& p=n.samples;
    for (auto& k:b.freeform->knots) {
        auto v=k.enclose(40);
        p.push_back({v[0][0].value(),v[1][0].value(),v[2][0].value()});
    }
    auto dotm=[](const M& a,const M& c) { return a[0]*c[0]+a[1]*c[1]+a[2]*c[2]; };
    auto min=[](const M& a,const M& c)->M { return {a[0]-c[0],a[1]-c[1],a[2]-c[2]}; };
    auto approximate=[](const V& v)->M { return {v[0].value(),v[1].value(),v[2].value()}; };
    std::vector<std::vector<Id>> edges;
    const auto pi=pi_d;
    for (auto& e:t.arcs) {
        auto& row=edges.emplace_back();
        auto& f=t.axes[e.i];
        auto o=approximate(f.o),u=approximate(f.ex),v=approximate(f.ey),w=approximate(f.ez);
        auto R=f.R.value(),r=f.r.value(),d=f.d.value();
        auto l=dotm(min(p[e.l],o),u),h1=dotm(min(p[e.r],o),u);
        row.push_back(e.l);
        for (int j=1;j<48;++j) {
            double x=l+(h1-l)*(1-dmath::cos(pi*j/48))/2;
            auto y=e.sy*std::sqrt(std::max(0.,(r-x+d)*(r+x-d)));
            auto z=e.sz*std::sqrt(std::max(0.,(R-x)*(R+x)));
            row.push_back(Id(p.size()));
            auto& m=p.emplace_back();
            for (int k=0;k<3;++k) m[k]=o[k]+u[k]*x+v[k]*y+w[k]*z;
        }
        row.push_back(e.r);
    }
    auto chain=[&](Id l,int sense) {
        std::vector<Id> row;
        Id a=b.loops[l].begin,j=a;
        do {
            auto k=h[j].next;
            if (t.direction[j]!=sense && t.direction[k]==sense) { a=k; break; }
            j=k;
        } while (j!=a);
        j=a;
        do {
            auto& r=edges[h[j].edge];
            if (r.front()==h[j].begin) row.insert(row.end(),r.begin(),r.end()-1);
            else row.insert(row.end(),r.rbegin(),r.rend()-1);
            j=h[j].next;
        } while (j!=a && t.direction[j]==sense);
        row.push_back(h[j].begin);
        if (sense<0) std::reverse(row.begin(),row.end());
        return row;
    };
    for (auto& face:b.faces) {
        auto a=chain(face.loops[0],1),c=chain(face.loops.back(),-1);
        auto& d=t.d[face.surface.definition];
        auto o=approximate(vector(d.p)),u=approximate(vector(d.axis));
        auto length=std::sqrt(dotm(u,u));
        for (auto& v:u) v/=length;
        auto radial=[&](Id i) {
            auto q=min(p[i],o);
            auto along=dotm(q,u);
            for (int k=0;k<3;++k) q[k]-=along*u[k];
            return q;
        };
        auto x=radial(a.front());
        M y{u[1]*x[2]-u[2]*x[1],u[2]*x[0]-u[0]*x[2],u[0]*x[1]-u[1]*x[0]};
        auto angle=[&](Id i) { auto v=radial(i); return dmath::atan2(dotm(y,v),dotm(x,v)); };
        // Topology and sense of the loops are already fixed. Now choose only the diagonals of the display strip
        // in the unrolled lateral.
        if (face.loops.size()==2) {
            c.pop_back();
            auto it=std::min_element(c.begin(),c.end(),[&](Id l,Id r){return std::abs(angle(l))<std::abs(angle(r));});
            std::rotate(c.begin(),it,c.end());
            c.push_back(c.front());
        }
        auto angles=[&](const std::vector<Id>& row) {
            std::vector<double> values{angle(row[0])};
            for (std::size_t j=1;j<row.size();++j) {
                double w=angle(row[j]);
                if (w<values.back()-pi) w+=2*pi;
                values.push_back(w);
            }
            return values;
        };
        auto l=angles(a),r=angles(c);
        auto three=[&](Id i,Id j,Id k) {
            if (i!=j && j!=k && k!=i) n.triangles.push_back({i,j,k});
        };
        std::size_t i=0,j=0;
        while (i+1<a.size() || j+1<c.size()) {
            if (j+1==c.size() || (i+1<a.size() && l[i+1]<=r[j+1])) {
                three(a[i],a[i+1],c[j]); ++i;
            } else {
                three(a[i],c[j+1],c[j]); ++j;
            }
        }
    }
    return n;
}
}

std::optional<BRep> triple_section(const std::vector<Operation>& ops) {
    if (ops.size()!=3 || ops[1].kind!=OpKind::cut || ops[2].kind!=OpKind::cut) return {};
    for (auto& a:ops) if (a.shape!=Shape::cyl) return {};
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    auto t=std::make_shared<Graph>();
    for (Id i=0;i<3;++i) {
        auto& a=ops[i];
        auto& f=t->axes[i];
        f=base(a,ops[(i+1)%3]);
        if (f.trim || f.equal || f.orthogonal) return {};
        t->d[i]=algebra::cylinder(a.corner,a.direction,a.radius);
        g.surfaces.push_back(t->d[i]);
    }
    auto s=algebra::cut(t->d[0],t->d[1],t->d[2]);
    if (s.component || s.points.size()!=8) return {};
    g.knots=std::move(s.points);
    for (Id i=0;i<3;++i) branches(g,*t,i);
    loops(b,*t);
    g.compute=[t,k=g.knots](std::size_t bits){return contribution(*t,k,bits);};
    g.mesh=[t](const BRep& bound){return mesh(bound,*t);};
    return b;
}
}
