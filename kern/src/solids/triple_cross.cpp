// Three perpendicular cylinders of equal radius through one point: exact B-rep and mesh.
#include "solids/triple_cross.h"
#include "solids/arc_flux.h"
#include "solids/free.h"

#include <algorithm>
#include <cmath>

namespace wkern::freeform {
namespace {

using Z = algebra::BigInt;
using Q = algebra::Fraction;
using V = algebra::volume::Three;
using Vec = std::array<double,3>;
using Index = std::pair<Q,Id>; // tan² of the arc angle from the pole, node index
struct Arc {
    std::vector<Index> knots;
    std::vector<Id> forward;
};
using Arcs = std::array<std::array<Arc,8>,3>; // pole axis, octant

Z in(const V& u, const V& v) { return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]; }
V cross(const V& a, const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
V short_len(const V& u) {
    auto d = gcd(u[0],gcd(u[1],u[2]));
    return {u[0]/d,u[1]/d,u[2]/d};
}
V integer(const Point& v) { return {v[0],v[1],v[2]}; }
Id bit(int i) { return Id(1)<<i; }
int sense(Id octant, int i) { return (octant&bit(i)) ? 1 : -1; }

// The plane normal to axis i through the two other axes has level d. With perpendicular axes the three such
// planes exist exactly if the axes have one point in common. The two end faces may still touch the poles.
bool choose(const std::vector<Operation>& ops, Geometry& g,
          std::array<algebra::Surface,3>& middle) {
    if (ops.size()!=3 || ops[0].kind!=OpKind::base || ops[1].kind!=OpKind::cut ||
        ops[2].kind!=OpKind::cut) return false;
    const Z R = ops[0].radius;
    std::array<V,3> axis;
    for (int i=0;i<3;++i) {
        const auto& a=ops[i];
        if (a.shape!=Shape::cyl || a.radius<=0 || compare(R,a.radius) ||
            a.direction==Point{} || a.length<=a.radius) return false;
        axis[i]=integer(a.direction);
        for (int j=0;j<i;++j) if (in(axis[i],axis[j]).sign()) return false;
        g.surfaces.push_back(algebra::cylinder(a.corner,a.direction,a.radius));
    }
    for (int i=0;i<3;++i) {
        const auto& u=axis[i];
        const auto d=in(u,integer(ops[(i+1)%3].corner)), n=in(u,u);
        if (compare(d,in(u,integer(ops[(i+2)%3].corner)))) return false;
        const auto h=d-in(u,integer(ops[i].corner)), l=ops[i].length-R;
        if (h.sign()<0 || compare(h*h,n*R*R)<0 || compare(h*h,n*l*l)>0)
            return false;
        middle[i]=algebra::face(ops[i].direction,d);
    }
    if (in(cross(axis[0],axis[1]),axis[2]).sign()<0) {
        std::swap(g.surfaces[1],g.surfaces[2]);
        std::swap(middle[1],middle[2]);
    }
    return true;
}

void knots(Geometry& g, Arcs& arcs, const std::array<algebra::Surface,3>& middle) {
    const auto& d=g.surfaces;
    auto angle=algebra::cut(d[0],d[1],d[2]);
    if (angle.component || angle.points.size()!=8) throw std::logic_error("triple intersections expected");
    auto octant=[&](const algebra::Point& p) {
        Id q=0;
        for (int i=0;i<3;++i) {
            int s=sign(middle[i],p);
            if (!s) throw std::logic_error("pool in open octant");
            if (s>0) q|=bit(i);
        }
        return q;
    };
    for (auto& p:angle.points) {
        const auto q=octant(p);
        for (auto& row:arcs) row[q].knots.emplace_back(1,Id(g.knots.size()));
        g.knots.push_back(std::move(p));
    }
    for (int k=0;k<3;++k) {
        const int i=(k+1)%3, j=(k+2)%3;
        auto& m=g.curves.emplace_back(d[i],d[j]);
        if (m.type()!=algebra::MillerType::two_ellipses)
            throw std::logic_error("two ellipses expected");
        auto poles=algebra::cut(middle[i],middle[j],d[i]);
        if (poles.component || poles.points.size()!=2) throw std::logic_error("two poles expected");
        for (auto& p:poles.points) {
            const auto s=sign(middle[k],p);
            for (Id q=0;q<8;++q)
                if (sense(q,k)==s) arcs[k][q].knots.emplace_back(0,Id(g.knots.size()));
            g.knots.push_back(std::move(p));
        }
        // The Miller chart has radial direction U+tV. On the seams t=-1 the squares of the tangents are
        // rational, also with a skew basis.
        const auto n=integer(d[i].axis), a=integer(d[j].axis), b=integer(d[k].axis);
        V u=n[0].sign() || n[1].sign() ? short_len({-n[1],n[0],0}) : V{1,0,0};
        V v=short_len(cross(n,u));
        for (int chart=0;chart<4;++chart) {
            const V w{u[0]-v[0],u[1]-v[1],u[2]-v[2]};
            auto y=in(w,a), z=in(w,b);
            auto low=y*y*in(b,b), high=z*z*in(a,a);
            // tan²=0 is the pole, tan²=1 is the shared triple intersection.
            if (low.sign() && compare(low,high)<0) {
                for (int branch:{-1,1}) {
                    auto p=m.point(chart,-1,branch).point;
                    if (sign(d[k],p)>=0) throw std::logic_error("chart seam outside the third cylinder");
                    arcs[k][octant(p)].knots.emplace_back(Q(low,high),Id(g.knots.size()));
                    g.knots.push_back(std::move(p));
                }
            }
            std::swap(u,v);
            for (auto& x:v) x=-x;
        }
    }
}

// On each of the three cylinders there are four pieces. The bound per quadrant is -min(|y|,|z|) <= x <=
// min(|y|,|z|) in local coordinates.
template<class F> void quadrants(F make) {
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        for (Id q=0;q<8;++q) {
            if (sense(q,i)*sense(q,j)*sense(q,k)>0) continue;
            make(i,j,k,q,q^bit(i));
        }
    }
}

void connections(BRep& b, Arcs& arcs) {
    for (int k=0;k<3;++k) for (Id q=0;q<8;++q) {
        auto& arc=arcs[k][q];
        auto& v=arc.knots;
        std::stable_sort(v.begin(),v.end(),[](auto& a,auto& e){return compare(a.first,e.first)<0;});
        if (v.size()<2 || compare(v.front().first,0) || compare(v.back().first,1))
            throw std::logic_error("incomplete ellipse arc");
        Curve m{-1};
        m.definition=Id(k);
        m.sense=-sense(q,(k+2)%3)*sense(q,k);
        for (std::size_t n=1;n<v.size();++n) {
            auto a=v[n-1].second, e=v[n].second;
            auto h=Id(b.half_edges.size()), r=Id(b.edges.size());
            b.edges.push_back({a,e,h,h+1,m});
            b.half_edges.push_back({a,none,h+1,none,r});
            b.half_edges.push_back({e,none,h,none,r});
            arc.forward.push_back(h);
        }
    }
    auto& shell=b.shells.emplace_back();
    quadrants([&](int i,int j,int k,Id q,Id s) {
        Id f=Id(b.faces.size()), l=Id(b.loops.size());
        std::vector<Id> loop;
        auto append=[&](const Arc& a,const Arc& e) {
            for (Id h:a.forward) loop.push_back(h);
            for (auto h=e.forward.rbegin();h!=e.forward.rend();++h) loop.push_back(b.half_edges[*h].opposite);
        };
        append(arcs[j][q],arcs[k][q]);
        append(arcs[k][s],arcs[j][s]);
        for (std::size_t n=0;n<loop.size();++n) {
            auto& h=b.half_edges[loop[n]];
            h.loop=l;
            h.next=loop[(n+1)%loop.size()];
        }
        b.loops.push_back({loop.front(),f});
        Surface d{-1,0};
        d.definition=Id(i);
        b.faces.push_back({d,1,0,{l}});
        shell.faces.push_back(f);
    });
}

Mesh sample_mesh(const BRep& bound,const Arcs& arcs) {
    const auto& g=*bound.freeform;
    Mesh mesh;
    for (const auto& p:g.knots) {
        auto cell=p.enclose(64);
        Vec x;
        for (int i=0;i<3;++i) x[i]=((cell[i][0]+cell[i][1])/2).value();
        mesh.samples.push_back(x);
    }
    std::array<Vec,3> base;
    Vec center{};
    for (int i=0;i<3;++i) {
        const auto u=integer(g.surfaces[i].axis);
        const auto d=in(u,integer(g.surfaces[(i+1)%3].p)), n=in(u,u);
        for (int j=0;j<3;++j) {
            base[i][j]=u[j].approximation()/std::sqrt(n.approximation());
            center[j]+=round_off(u[j]*d,n);
        }
    }
    const double r=double(g.surfaces[0].r);
    const int m=int(std::clamp(std::ceil(std::sqrt(r/(1600.*double(g.unit)))),6.,48.));
    // All arcs get the same angle grid, supplemented with the chart seams. The two adjacent faces use the same
    // indices per arc.
    std::vector<Q> grid;
    for (int j=0;j<=m;++j) grid.emplace_back(j*j,m*m);
    for (const auto& row:arcs) for (const auto& arc:row)
        for (const auto& node:arc.knots) grid.push_back(node.first);
    std::stable_sort(grid.begin(),grid.end(),[](const Q& a,const Q& b){return compare(a,b)<0;});
    grid.erase(std::unique(grid.begin(),grid.end(),
                  [](const Q& a,const Q& b){return compare(a,b)==0;}),grid.end());
    std::array<std::array<std::vector<Id>,8>,3> rows;
    for (int k=0;k<3;++k) for (Id q=0;q<8;++q) {
        auto& row=rows[k][q];
        auto it=arcs[k][q].knots.begin();
        for (const auto& t:grid) {
            if (!compare(it->first,t)) {
                row.push_back(it++->second);
                continue;
            }
            auto p=center;
            double c=r/std::sqrt(1+t.value()), s=c*std::sqrt(t.value());
            for (int i=0;i<3;++i) for (int j=0;j<3;++j)
                p[j]+=sense(q,i)*(i==k ? c : s)*base[i][j];
            row.push_back(Id(mesh.samples.size()));
            mesh.samples.push_back(p);
        }
    }
    auto strip=[&](const std::vector<Id>& a,const std::vector<Id>& e) {
        for (std::size_t j=1;j<a.size();++j) {
            mesh.triangles.push_back({a[j-1],a[j],e[j]});
            if (j>1) mesh.triangles.push_back({a[j-1],e[j],e[j-1]});
        }
    };
    quadrants([&](int,int j,int k,Id q,Id s) {
        strip(rows[j][q],rows[j][s]);
        strip(rows[k][s],rows[k][q]);
    });
    return mesh;
}

} // namespace

std::optional<BRep> triple_crossing(const std::vector<Operation>& ops) {
    if (ops.size()!=3) return std::nullopt;
    BRep b;
    b.freeform=std::make_shared<Geometry>();
    auto& g=*b.freeform;
    std::array<algebra::Surface,3> middle{};
    if (!choose(ops,g,middle)) return std::nullopt;
    auto arcs=std::make_shared<Arcs>();
    knots(g,*arcs,middle);
    connections(b,*arcs);
    g.compute=[r=ops[0].radius,arcs](std::size_t p){
        // Take the common axis point as origin. The octant arcs have congruent directed lateral contributions.
        using namespace algebra::volume;
        const Series zero{p+32,{{}}};
        auto x=root(zero.constant(Z(r)*r)/2);
        Bounds lower{x.c[0].l,x.c[0].h,Z(1).shift(x.bits)};
        auto arc=arc_flux(algebra::cylinder({},{1,0,0},r),algebra::cylinder({},{0,1,0},r),
                           1,1,lower,{r,r,1},0,3,p);
        Bounds sum;
        for (auto& axis:*arcs) for (auto& e:axis) if (!e.forward.empty()) sum=sum+arc;
        return sum;
    };
    g.mesh=[arcs](const BRep& bound){return sample_mesh(bound,*arcs);};
    return b;
}

} // namespace wkern::freeform
