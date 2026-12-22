// Two cylinders with parallel axes: exact B-rep, volume and mesh.
#include "solids/parallel_cylinders.h"
#include "core/mesh_settings.h"
#include "solids/free.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using Z=algebra::BigInt;
using Q=algebra::Fraction;
using X=algebra::Real;
using P=algebra::Poly;
using V=algebra::volume::Three;
using G=algebra::volume::Bounds;
using Vec=std::array<double,3>;
Z dot(const V& a,const V& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V vector(const Point& p) {return {p[0],p[1],p[2]};}

struct Connection {
    std::vector<Id> row;
    Id created() {
        auto i=Id(row.size());
        row.push_back(i);
        return i;
    }
    Id find(Id i) {
        while (i!=row[i]) {row[i]=row[row[i]]; i=row[i];}
        return i;
    }
    void couple(Id i,Id j) {row[find(i)]=find(j);}
};

// x is the fraction of the axis distance. y = 0 on the line through the centers, y = ±1 or ±2 on the two
// circles. z is the projection on the common (unnormalized) axis.
using Place=std::array<int,3>;
struct Wall {
    std::array<Id,4> v,e;
    std::array<Place,4> p;
    Id surface;
    int sense;
};

struct Height { Z a; Coord b=0; }; // a+b sqrt(N)
int sign(const Z& a,const Z& b,const Z& n) {
    if (!b.sign() || a.sign()==b.sign()) return a.sign();
    if (!a.sign()) return b.sign();
    return a.sign()*compare(a*a,b*b*n);
}

// Substitute the old joint parameter as a rational function of the new root. The homogeneous degree is the same
// for all four coordinates.
P replace(const P& p,int degree,const P& t,const P& d) {
    P f=p[degree],power=1;
    for (int i=degree-1;i>=0;--i) {
        power=power*d;
        f=f*t+p[i]*power;
    }
    return f;
}

struct Grid {
    V a,n,u,w;
    Z N,W;
    std::array<P,2> q; // y²=q(x)/N
    std::array<Height,2> low,high;
    std::vector<X> x;
    std::vector<Height> z;
    std::vector<Wall> walls;
    std::vector<Place> positions;
    Connection knots,edges;
    std::map<std::vector<Place>,Wall> open;


    Place spot(Place p) const {
        auto& t=x[p[0]];
        if (p[1]) {
            if (!sign(q[std::abs(p[1])-1],t)) p[1]=0;
            else if (!sign(q[0]-q[1],t)) p[1]=p[1]<0 ? -1 : 1;
        }
        return p;
    }
    int cmp(const Height& l,const Height& h) const {
        return sign(l.a-h.a,Z(l.b)-h.b,N);
    }
    algebra::Point point(Place p,Geometry& g,Id id) const {
        const auto& t=x[p[0]];
        const auto& h=z[p[2]];
        const int c=p[1],s=c<0?-1:1;
        // P=a+(z n+x u)/N + s w sqrt(q(x)/(N W)).
        auto r=c ? extend(t,q[std::abs(c)-1]*(N*W)) :
                   algebra::Extension{t,P::x(),0,1};
        std::array<P,3> xyz;
        for (int j=0;j<3;++j) xyz[j]=((a[j]*N+h.a*n[j])*r.d+u[j]*r.t)*W+s*w[j]*r.w;
        auto d=r.d*(N*W);
        if (!h.b) return {r.y,xyz,d};
        g.caps.at(Id(2+p[2])).local.emplace(id,algebra::Point(r.y,xyz,d));
        auto y=extend(r.y,P(N));
        auto degree=std::max({d.degree(),xyz[0].degree(),xyz[1].degree(),xyz[2].degree()});
        d=replace(d,degree,y.t,y.d);
        for (int j=0;j<3;++j)
            xyz[j]=replace(xyz[j],degree,y.t,y.d)*N*y.d+n[j]*h.b*y.w*d;
        return {y.y,xyz,d*N*y.d};
    }

    // Only equal two-dimensional cell boundaries connect material. A loose line contact keeps its own edge
    // along each sector.
    void append(Wall f) {
        std::vector<Place> key;
        for (int j=0;j<4;++j) if (f.e[j]!=none) key.push_back(positions[f.v[j]]);
        if (key.size()<3) return;
        std::stable_sort(key.begin(),key.end());
        auto [it,created]=open.emplace(key,f);
        if (created) return;
        auto& b=it->second;
        for (int i=0;i<4;++i) if (f.e[i]!=none) {
            bool coupled=false;
            for (int j=0;j<4;++j) if (b.e[j]!=none &&
                    positions[f.v[i]]==positions[b.v[(j+1)%4]] &&
                    positions[f.v[(i+1)%4]]==positions[b.v[j]]) {
                knots.couple(f.v[i],b.v[(j+1)%4]);
                edges.couple(f.e[i],b.e[j]);
                coupled=true;
            }
            if (!coupled) throw std::logic_error("profile cell without neighbor");
        }
        open.erase(it);
    }

    void grid_cell(int i,int j,int l,int h) {
        std::map<Place,Id> points;
        std::map<std::pair<Id,Id>,Id> flanks;
        std::array<Place,8> p;
        std::array<Id,8> v;
        for (int k=0;k<8;++k) {
            p[k]={i+(k&1),(k&2)?h:l,j+(k>>2)};
            auto pos=spot(p[k]);
            auto [it,created]=points.emplace(pos,none);
            if (created) {
                it->second=knots.created();
                positions.push_back(pos);
            }
            v[k]=it->second;
        }
        auto wall=[&](std::array<int,4> order,Id d,int sense) {
            Wall f{};
            f.surface=d; f.sense=sense;
            for (int k=0;k<4;++k) {
                int t=order[k];
                f.p[k]=p[t];
                f.v[k]=v[t];
                auto a=v[t],b=v[order[(k+1)%4]];
                f.e[k]=none;
                if (a==b) continue;
                auto [it,created]=flanks.emplace(std::minmax(a,b),none);
                if (created) it->second=edges.created();
                f.e[k]=it->second;
            }
            append(f);
        };
        wall({0,4,6,2},none,0);
        wall({1,3,7,5},none,0);
        wall({0,1,5,4},Id(std::abs(l)-1),l<0?1:-1);
        wall({6,7,3,2},Id(std::abs(h)-1),h>0?1:-1);
        wall({2,3,1,0},Id(2+j),-1);
        wall({4,5,7,6},Id(3+j),1);
    }

    void divide(OpKind operation) {
        for (const auto& p:{q[0],q[1],q[0]-q[1]})
            if (p.degree()>0) for (auto& t:isolate(p)) x.push_back(std::move(t));
        std::stable_sort(x.begin(),x.end(),[](auto& a,auto& b){return order(a,b)<0;});
        x.erase(std::unique(x.begin(),x.end(),[](auto& a,auto& b){return !order(a,b);}),x.end());
        // Split a full half circle without intermediate nodes. Avoid needless cuts right next to the common
        // tangent direction.
        for (int i=0;i<2;++i)
            for (int j=1;j<int(x.size());++j)
                if (!sign(q[i],x[j-1]) && !sign(q[i],x[j])) {
                    x.emplace(x.begin()+j,i);
                    break;
                }
        z={low[0],low[1],high[0],high[1]};
        std::stable_sort(z.begin(),z.end(),[&](auto& l,auto& h){return cmp(l,h)<0;});
        z.erase(std::unique(z.begin(),z.end(),[&](auto& l,auto& h){return !cmp(l,h);}),z.end());
        for (int i=0;i+1<int(x.size());++i) {
            auto& a0=x[i]; auto& a1=x[i+1];
            while (compare(a0.high(),a1.low())>=0) {a0.refine();a1.refine();}
            X t((a0.high()+a1.low())/2);
            std::vector<int> row{0};
            for (int k=0;k<2;++k) if (sign(q[k],t)>0) row.push_back(k+1);
            if (row.size()==3) {
                int k=sign(q[0]-q[1],t);
                if (k>0) std::swap(row[1],row[2]);
                if (!k) row.pop_back();
            }
            for (int j=0;j+1<int(z.size());++j) {
                for (int k=1;k<int(row.size());++k) {
                    auto inner=[&](int c) {
                        return cmp(z[j],low[c])>=0 && cmp(z[j+1],high[c])<=0 &&
                               sign(q[c]-q[row[k]-1],t)>=0;
                    };
                    bool l=inner(0),r=inner(1);
                    bool full=operation==OpKind::min ? l && !r : operation==OpKind::plus ? l || r : l && r;
                    if (full) {
                        grid_cell(i,j,row[k-1],row[k]);
                        grid_cell(i,j,-row[k],-row[k-1]);
                    }
                }
            }
        }
        for (auto& [key,f]:open) {
            if (f.surface==none) throw std::logic_error("open profile cell");
            for (auto& k:f.v) k=knots.find(k);
            for (auto& k:f.e) if (k!=none) k=edges.find(k);
            walls.push_back(f);
        }
        open.clear();
    }
    void bound(BRep& b) const {
        auto& g=*b.freeform;
        auto& h=b.half_edges;
        std::map<Id,Id> points,flanks;
        std::map<std::pair<Id,Id>,Id> slices;
        for (auto& f:walls) {
            Id l=Id(b.loops.size()),start=Id(h.size());
            b.loops.push_back({start,Id(b.faces.size())});
            Surface d{-1,0}; d.definition=f.surface;
            b.faces.push_back({d,f.sense,none,{l}});
            for (int i=0;i<4;++i) {
                if (f.e[i]==none) continue;
                auto [it,created]=points.emplace(f.v[i],Id(g.knots.size()));
                if (created) g.knots.push_back(point(positions[f.v[i]],g,it->second));
                Id j=Id(h.size());
                auto [flank,initially]=flanks.emplace(f.e[i],j);
                h.push_back({it->second,j+1,none,l,none});
                if (initially) continue;
                Id opposite=flank->second;
                h[j].opposite=opposite;
                h[opposite].opposite=j;
                h[j].edge=h[opposite].edge=Id(b.edges.size());
                Id neighbor=b.faces[b.loops[h[opposite].loop].face].surface.definition;
                Curve k{-1};
                if (neighbor!=f.surface) {
                    auto [s,fresh]=slices.emplace(std::minmax(neighbor,f.surface),Id(g.curves.size()));
                    if (fresh) g.curves.emplace_back(g.surfaces[neighbor],g.surfaces[f.surface]);
                    k.definition=s->second;
                }
                b.edges.push_back({h[opposite].begin,it->second,opposite,j,k});
            }
            h.back().next=start;
        }
        for (Id i=0;i<b.faces.size();++i) if (b.faces[i].shell==none) {
            Id id=Id(b.shells.size());
            auto& shell=b.shells.emplace_back();
            Id upper=none;
            std::vector<Id> todo{i};
            while (!todo.empty()) {
                auto k=todo.back(); todo.pop_back();
                auto& f=b.faces[k];
                if (f.shell!=none) continue;
                f.shell=id;
                shell.faces.push_back(k);
                if (f.surface.definition>=2 &&
                    (upper==none || f.surface.definition>b.faces[upper].surface.definition)) upper=k;
                auto begin=b.loops[f.loops.front()].begin,j=begin;
                do {
                    if (h[j].opposite==none) throw std::logic_error("open parallel edge");
                    todo.push_back(b.loops[h[h[j].opposite].loop].face);
                    j=h[j].next;
                } while (j!=begin);
            }
            if (upper==none) throw std::logic_error("shell without cap");
            shell.cavity=b.faces[upper].sense<0;
        }
    }

    // Row along x; for an end station the adjacent strips share the whole column. A tangent line gets one
    // column per material sector.
    Mesh mesh(const Geometry& g) const {
        Mesh out;
        double L=std::sqrt(N.approximation()),D=std::sqrt(W.approximation())/L;
        double radius=double(std::max(g.surfaces[0].r,g.surfaces[1].r))/double(g.unit);
        int standard=int(std::clamp(std::ceil(3.2*std::sqrt(radius/1600)),detail::mesh_minimum(6.,24.),192.));
        std::map<Id,Id> points;
        std::map<std::pair<Id,int>,Id> arc;
        std::vector<double> distances;
        for (auto& t:x) { t.refine(98); distances.push_back(t.low().value()*D); }
        auto append=[&](Vec p) {
            auto k=Id(out.samples.size());
            out.samples.push_back(p);
            return k;
        };
        Vec base,ex,ey,ez;
        for (int i=0;i<3;++i) {
            base[i]=a[i].approximation();
            ex[i]=u[i].approximation()/(N.approximation()*D);
            ey[i]=w[i].approximation()/std::sqrt(W.approximation());
            ez[i]=n[i].approximation()/L;
        }
        auto position=[&](int c,int j,double t) {
            double height=z[j].a.approximation()/L+double(z[j].b);
            double y=0;
            if (c) {
                auto r=double(g.surfaces[std::abs(c)-1].r);
                double l=t-(q[1][1].sign() ? D*(std::abs(c)-1) : 0.);
                y=(c<0?-1.:1.)*std::sqrt(std::max(0.,(r-l)*(r+l)));
            }
            Vec p;
            for (int k=0;k<3;++k) p[k]=base[k]+t*ex[k]+y*ey[k]+height*ez[k];
            return p;
        };
        for (const auto& f:walls) {
            Id prior[3]{};
            // For a very narrow strip the cosine distribution would give several intermediate columns that fall
            // on the end column in binary32.
            const auto i=f.p[0][0];
            const int m=detail::fine_mesh && distances[i+1]-distances[i] <
                1e-5*double(std::min(g.surfaces[0].r,g.surfaces[1].r)) ? 2 : standard;
            for (int j=0;j<=m;++j) {
                Id t_now[3]{};
                double s=(1-dmath::cos(pi_d*j/m))/2;
                double t=(1-s)*distances[i]+s*distances[i+1];
                for (int r:{0,2}) {
                    if (!j || j==m) {
                        auto v=f.v[!r ? (j?1:0) : (j?2:3)];
                        auto [it,created]=points.emplace(v,Id(out.samples.size()));
                        auto& p=positions[v];
                        if (created) append(position(p[1],p[2],distances[p[0]]));
                        t_now[r]=it->second;
                    } else {
                        auto [it,created]=arc.emplace(std::make_pair(f.e[r],j),Id(out.samples.size()));
                        auto& p=f.p[r];
                        if (created) append(position(p[1],p[2],t));
                        t_now[r]=it->second;
                    }
                }
                if (t_now[0]==t_now[2]) t_now[1]=t_now[0];
                else {
                    Vec pa=out.samples[t_now[0]],pb=out.samples[t_now[2]],p;
                    for (int k=0;k<3;++k) p[k]=(pa[k]+pb[k])/2;
                    if (j && j!=m) t_now[1]=append(p);
                    else {
                        auto [it,created]=arc.emplace(std::make_pair(f.e[j?1:3],0),Id(out.samples.size()));
                        if (created) append(p);
                        t_now[1]=it->second;
                    }
                }
                for (int k=0;j && k<2;++k) {
                    if (t_now[k]!=t_now[k+1]) out.triangles.push_back({prior[k],t_now[k],t_now[k+1]});
                    if (prior[k]!=prior[k+1]) out.triangles.push_back({prior[k],t_now[k+1],prior[k+1]});
                }
                for (int k=0;k<3;++k) prior[k]=t_now[k];
            }
        }
        return out;
    }
};
} // namespace

std::optional<BRep> parallel(const std::vector<Operation>& ops) {
    if (ops.size()!=2 || ops[0].shape!=Shape::cyl || ops[1].shape!=Shape::cyl) return std::nullopt;
    auto& a=ops[0]; auto& b=ops[1];
    if (b.kind!=OpKind::min && b.kind!=OpKind::plus && b.kind!=OpKind::cut) return std::nullopt;
    auto o=std::make_shared<Grid>();
    auto& r=*o;
    r.n=vector(a.direction);
    V m=vector(b.direction);
    r.N=dot(r.n,r.n);
    auto c=dot(m,r.n);
    if (!c.sign() || compare(c*c,r.N*dot(m,m))) return std::nullopt;
    auto L=r.N.root_floor();
    const bool irrational=compare(L*L,r.N)!=0;
    r.a=vector(a.corner);
    auto v=vector(b.corner);
    for (int i=0;i<3;++i) v[i]-=r.a[i];
    auto H=dot(v,r.n);
    // With coincident axes an arbitrary non-parallel vector determines the direction in which the transverse
    // plane is divided into strips.
    bool coaxial=compare(dot(v,v)*r.N,H*H)==0;
    if (coaxial) v=r.n[0].sign() ? V{0,1,0} : V{1,0,0};
    auto vn=dot(v,r.n);
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        r.w[i]=r.n[j]*v[k]-r.n[k]*v[j];
        r.u[i]=r.N*v[i]-vn*r.n[i];
    }
    r.W=dot(r.w,r.w);
    auto cap=[&](Z begin,Coord h) {
        return irrational ? Height{begin,h} : Height{begin+L*h};
    };
    r.low={Height{0},Height{H}};
    r.high={cap(0,a.length),cap(H,c.sign()*b.length)};
    if (c.sign()<0) std::swap(r.low[1],r.high[1]);
    for (int i=0;i<2;++i) {
        P t=P::x()-(coaxial ? 0 : i);
        r.q[i]=r.N*ops[i].radius*ops[i].radius-r.W*t*t;
    }
    r.divide(b.kind);
    BRep out;
    out.freeform=std::make_shared<Geometry>();
    auto& g=*out.freeform;
    for (auto& p:ops) g.surfaces.push_back(algebra::cylinder(p.corner,p.direction,p.radius));
    for (auto& h:r.z) {
        if (h.b) g.caps.emplace(Id(g.surfaces.size()),EndCap{a.direction,h.b,{}});
        g.surfaces.push_back(algebra::face(a.direction,h.a+dot(r.n,r.a)));
    }
    r.bound(out);
    g.compute=[o,radii=std::array<Coord,2>{a.radius,b.radius}](std::size_t bits) {
        // Use the field along the common axis with length z. Only the directed closing faces give flux. Their
        // area is the loop integral of -y dx. The vertical seams cancel.
        using namespace algebra::volume;
        const Series zero{bits+32,{{}}};
        const auto norm=root(zero.constant(o->N));
        const auto width=root(zero.constant(o->W)/o->N);
        std::vector<std::array<std::optional<Series>,2>> ready(o->x.size());
        auto value=[&](int arc,int j) {
            if (!arc) return zero;
            const int k=std::abs(arc)-1;
            auto& w=ready[j][k];
            if (!w) {
                const auto& t=o->x[j];
                const Z radius=radii[k];
                auto u=zero.constant(bounds(t,zero.bits));
                if (k && o->q[1][1].sign()) u=u-1;
                u=u*width;
                auto kw=radius*radius-u*u;
                if (kw.c[0].l.sign()<0) {
                    // The end point lies on the half circle by construction. At an axis extreme the height is
                    // exactly zero.
                    kw.c[0].l=0;
                    if (!sign(o->q[k],t)) kw.c[0].h=0;
                }
                const auto v=root(kw);
                // Twice the antiderivative of the positive half circle.
                w=u*v+atan(u/(radius+v))*(2*radius*radius);
            }
            return arc>0 ? *w:-*w;
        };
        auto sum=zero;
        for (const auto& f:o->walls) if (f.surface>=2) {
            const auto& h=o->z[f.p[0][2]];
            const auto z=zero.constant(h.a)/norm+h.b;
            auto edge=[&](int c) { return value(c,f.p[2][0])-value(c,f.p[0][0]); };
            // The two loops already run in opposite sense.
            sum=sum+(edge(f.p[2][1])-edge(f.p[0][1]))*z;
        }
        return G{sum.c[0].l,sum.c[0].h,Z(2).shift(zero.bits)};
    };
    g.mesh=[o](const BRep& bound){return o->mesh(*bound.freeform);};
    return out;
}

} // namespace wkern::freeform
