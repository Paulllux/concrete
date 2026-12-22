// Block fused with a sphere (rounded box), optionally with cylindrical recesses in the caps.
#include "solids/rounded_block.h"
#include "solids/meridian.h"
#include "core/mesh_settings.h"
#include "solids/free.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <tuple>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
namespace i = algebra::volume;
using D = algebra::Surface;
using S = algebra::Kind;

Point axis(int k, int sign = 1) {
    Point n{};
    n[k] = sign;
    return n;
}

// Every node is c + r*n with c a corner of the inner block and n a signed unit vector. So the circular arcs
// have integer end points too.
struct Node {
    Point c, n;
};

// The planar rectangle and the funnel share the complete outermost ring. Each corner sees the whole quarter
// circle in its quadrant because both its coordinate distances are larger than the radius of the hole.
void cap_mesh(Mesh& mesh,const D& torus,int sense,const std::array<Id,4>& angle) {
    const auto& c=torus.p;
    const auto r=double(torus.r);
    const int n=int(detail::mesh_minimum(8,24)),count=4*n;
    const double step=pi_d/(2*n);
    auto face=[&](Id a,Id b,Id d) {
        if (sense<0) std::swap(b,d);
        mesh.triangles.push_back({a,b,d});
    };
    auto ring=[&](int j) {
        auto start=Id(mesh.samples.size());
        double rho=r*(1-dmath::sin(j*step)),z=double(c[2])+sense*r*dmath::cos(j*step);
        for (int k=0;k<count;++k)
            mesh.samples.push_back({double(c[0])+rho*dmath::cos(k*step),double(c[1])+rho*dmath::sin(k*step),z});
        return start;
    };
    auto outer=ring(0);
    for (int j=0;j<4;++j) {
        face(angle[(j+3)%4],angle[j],outer+j*n);
        for (int k=j*n;k<(j+1)*n;++k)
            face(angle[j],outer+(k+1)%count,outer+k);
    }
    for (int j=1;j<=n;++j) {
        Id inner;
        if (j==n) {
            inner=Id(mesh.samples.size());
            mesh.samples.push_back({double(c[0]),double(c[1]),double(c[2])});
        } else inner=ring(j);
        for (int k=0;k<count;++k) {
            int t=(k+1)%count;
            face(outer+k,outer+t,j==n ? inner:inner+t);
            if (j<n) face(outer+k,inner+t,inner+k);
        }
        outer=inner;
    }
}

Mesh sample_mesh(const BRep& b, const std::vector<Node>& points, Coord r) {
    Mesh mesh;
    constexpr int N = 8; // subdivision per quarter circle, only for the mesh
    auto sample_point = [&](const Point& c, const Point& n) {
        const auto id = Id(mesh.samples.size());
        const double s = double(r) / std::sqrt(double(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]));
        auto& p = mesh.samples.emplace_back();
        for (int k = 0; k < 3; ++k) p[k] = double(c[k])+s*double(n[k]);
        return id;
    };
    for (const auto& p : points) sample_point(p.c, p.n);
    std::vector<std::array<Id,N+1>> arc;
    for (const auto& e : b.edges) {
        auto& row = arc.emplace_back();
        if (e.a>=points.size()) continue; // the funnel is sampled in one go
        const auto& a = points[e.a];
        const auto& z = points[e.b];
        row[0] = e.a;
        row[N] = e.b;
        if (a.c != z.c) continue;
        for (int j = 1; j < N; ++j) {
            Point n;
            for (int k = 0; k < 3; ++k) n[k] = (N-j)*a.n[k]+j*z.n[k];
            row[j] = sample_point(a.c, n);
        }
    }
    for (const auto& v : b.faces) {
        const auto kind = b.freeform->surfaces[v.surface.definition].kind;
        if (kind==S::torus) continue;
        Id h = b.loops[v.loops.front()].begin;
        std::array<Id,4> side{};
        for (int j = 0; j < (kind == S::sphere ? 3 : 4); ++j) {
            side[j] = h;
            h = b.half_edges[h].next;
        }
        auto edge = [&](int k, int j) {
            Id e = b.half_edges[side[k]].edge;
            return arc[e][b.edges[e].forward == side[k] ? j : N-j];
        };
        if (v.loops.size()==2) {
            auto t=b.half_edges[b.loops[v.loops[1]].begin].opposite;
            auto f=b.loops[b.half_edges[t].loop].face;
            const auto& torus=b.freeform->surfaces[b.faces[f].surface.definition];
            std::array<Id,4> angle{};
            for (auto k:side) {
                Id i=b.half_edges[k].begin;
                auto& p=points[i].c;
                angle[p[0]>torus.p[0] ? (p[1]>torus.p[1]?0:3) : (p[1]>torus.p[1]?1:2)]=i;
            }
            cap_mesh(mesh,torus,int(points[angle[0]].n[2]),angle);
        } else if (kind != S::sphere) {
            // On the cylinder faces sides 0 and 2 are the two arcs.
            int step = kind == S::plane ? N : 1;
            for (int j = 0; j < N; j += step) {
                Id a = edge(0,j), p = edge(0,j+step), q = edge(2,N-j-step), d = edge(2,N-j);
                mesh.triangles.push_back({a,p,q});
                mesh.triangles.push_back({a,q,d});
            }
        } else {
            // Barycentric grid in the octant. The three edges use the same samples as their neighbors, also
            // with a collapsed inner block.
            Id grid[N+1][N+1];
            const auto& a = points[edge(0,0)];
            const auto& p = points[edge(1,0)];
            const auto& q = points[edge(2,0)];
            for (int x = 0; x <= N; ++x) for (int y = 0; y <= N-x; ++y) {
                auto& id = grid[x][y];
                if (!y) id = edge(0,x);
                else if (x+y == N) id = edge(1,y);
                else if (!x) id = edge(2,N-y);
                else {
                    Point n;
                    for (int k = 0; k < 3; ++k)
                        n[k] = (N-x-y)*a.n[k]+x*p.n[k]+y*q.n[k];
                    id = sample_point(a.c, n);
                }
            }
            for (int x = 0; x < N; ++x) for (int y = 0; y < N-x; ++y) {
                Id p0 = grid[x][y], p1 = grid[x+1][y], p2 = grid[x][y+1];
                mesh.triangles.push_back({p0,p1,p2});
                if (x+y+1 < N) mesh.triangles.push_back({p1,grid[x+1][y+1],p2});
            }
        }
    }
    return mesh;
}

class Block {
    const Coord r;
    BRep b;
    std::vector<Node> points;
    std::map<Point,Id> knots;
    std::map<std::pair<Id,Id>,Id> edges;
    std::map<std::pair<Point,Point>,Id> laterals;

    Id node(Point c, int k, int sign) {
        Point p = c;
        p[k] += sign*r;
        auto [it, created] = knots.emplace(p, Id(points.size()));
        if (created) {
            b.freeform->knots.emplace_back(p);
            points.push_back({c,axis(k,sign)});
        }
        return it->second;
    }

    D seam(const Node& a, const Node& z) const {
        // If a size of the inner block is zero, two adjacent octants or quarter cylinders share a surface. Then
        // use the plane through the seam.
        if (a.c == z.c) {
            for (int k = 0; k < 3; ++k)
                if (!a.n[k] && !z.n[k]) return algebra::face(axis(k), a.c[k]);
        }
        return algebra::face(a.n, BigInt(a.n[0])*a.c[0]+BigInt(a.n[1])*a.c[1]+
                                  BigInt(a.n[2])*a.c[2]+r);
    }

    void face(const D& d, std::vector<Id> loop, int sense) {
        auto& g = *b.freeform;
        Id f = Id(b.faces.size()), l = Id(b.loops.size()), start = Id(b.half_edges.size());
        Surface surface{-1,0};
        Id nr = Id(g.surfaces.size());
        if (d.kind != S::plane) nr = laterals.emplace(std::make_pair(d.p,d.axis),nr).first->second;
        if (nr == g.surfaces.size()) g.surfaces.push_back(d);
        surface.definition = nr;
        b.faces.push_back({surface,1,0,{l}});
        b.shells[0].faces.push_back(f);
        b.loops.push_back({start,f});
        if (sense < 0) std::reverse(loop.begin(), loop.end());
        const auto n = Id(loop.size());
        for (Id j = 0; j < n; ++j) {
            Id a = loop[j], z = loop[(j+1)%n], h = start+j;
            auto [it, created] = edges.emplace(std::minmax(a,z), Id(b.edges.size()));
            Id e = it->second, opposite = none;
            if (created) b.edges.push_back({a,z,h,none,{-1}});
            else {
                auto& edge = b.edges[e];
                if (edge.back != none || edge.a != z || edge.b != a)
                    throw std::logic_error("wrongly directed rounded-block edge");
                edge.back = h;
                opposite = edge.forward;
                b.half_edges[opposite].opposite = h;
                const Id neighbor = b.loops[b.half_edges[opposite].loop].face;
                const Id id = b.faces[neighbor].surface.definition;
                edge.curve.definition = Id(g.curves.size());
                g.curves.emplace_back(d,id == nr ? seam(points[a],points[z]) : g.surfaces[id]);
            }
            b.half_edges.push_back({a,start+(j+1)%n,opposite,l,e});
        }
    }

public:
    explicit Block(Coord radius) : r(radius) {
        b.freeform = std::make_shared<Geometry>();
        b.shells.emplace_back();
    }

    BRep make(Point c, Point length) {
        for (int k = 0; k < 3; ++k) {
            if (length[k] <= 0 || r <= 0 || r > length[k]/2)
                throw std::invalid_argument("invalid radius for block fillet");
            if (c[k] > (std::numeric_limits<Coord>::max)()-length[k])
                throw Unsupported("end point of rounded block outside 64 bits");
            c[k] += r;
            length[k] -= 2*r;
        }
        for (int mask = 0; mask < 8; ++mask) {
            Point p = c;
            int s[3];
            for (int k = 0; k < 3; ++k) {
                s[k] = mask & (1<<k) ? 1 : -1;
                if (s[k] > 0) p[k] += length[k];
            }
            face(algebra::sphere(p,r), {node(p,0,s[0]),node(p,1,s[1]),node(p,2,s[2])},
                 s[0]*s[1]*s[2]);
            for (int k = 0; k < 3; ++k) {
                int u = (k+1)%3, v = (k+2)%3;
                if (s[k] < 0 && length[k]) {
                    Point q = p;
                    q[k] += length[k];
                    face(algebra::cylinder(p,axis(k),r),
                         {node(p,u,s[u]),node(p,v,s[v]),node(q,v,s[v]),node(q,u,s[u])},
                         s[u]*s[v]);
                }
                if (s[u] < 0 && s[v] < 0 && length[u] && length[v]) {
                    Point a = p, q = p;
                    a[u] += length[u];
                    q[v] += length[v];
                    Point t = a;
                    t[v] += length[v];
                    int z = s[k];
                    face(algebra::face(axis(k,z),BigInt(p[k])*z+r),
                         {node(p,k,z),node(a,k,z),node(t,k,z),node(q,k,z)},z);
                }
            }
        }
        // Inner block, six planar layers, four quarter cylinders per axis and eight sphere octants.
        BigInt x = length[0], y = length[1], z = length[2], radius = r;
        BigInt straight = x*y*z + 2*radius*(x*y+y*z+z*x);
        b.freeform->compute = [=](std::size_t bits) {
            return i::Bounds{straight,straight} + i::cylinder(radius,x+y+z,bits) + i::sphere(radius,bits);
        };
        b.freeform->mesh = [p = std::move(points), radius = r](const BRep& bound) {
            return sample_mesh(bound,p,radius);
        };
        return std::move(b);
    }
};

// The funnel ends on the axis. The other boundary is the full touch circle of the planar cap with the inside of
// the horn torus.
void funnel(BRep& b,Point p,Coord r,int sense) {
    auto& g=*b.freeform;
    Id cap=none;
    for (Id j=0;j<b.faces.size();++j) {
        auto& d=g.surfaces[b.faces[j].surface.definition];
        if (d.kind==S::plane && d.axis==axis(2,sense)) cap=j;
    }
    if (cap==none) throw std::logic_error("round plate without cap");
    Id f=Id(b.faces.size()),l=Id(b.loops.size()),h=Id(b.half_edges.size());
    Id d=Id(g.surfaces.size()),a=Id(g.knots.size());
    g.surfaces.push_back(algebra::torus(p,axis(2),r,r));
    b.shells.front().faces.push_back(f);
    b.faces.push_back({{-1,0,{},{},d},1,0,{l}});
    b.faces[cap].loops.push_back(l+1);
    b.loops.push_back({h,f});
    b.loops.push_back({h+1,cap});
    p[2]+=sense*r;
    const auto cylinder=algebra::cylinder(p,axis(2),r);
    for (Id j=0;j<4;++j) {
        auto q=p;
        q[j%2]+=(j<2?r:-r)*(j%2?sense:1);
        g.knots.emplace_back(q);
        Id e=Id(b.edges.size()),i=h+2*j,k=Id(g.curves.size());
        g.curves.emplace_back(cylinder,g.surfaces[b.faces[cap].surface.definition]);
        b.edges.push_back({a+j,a+(j+1)%4,i,i+1,{-1,{},0,{},k}});
        b.half_edges.push_back({a+j,h+2*((j+1)%4),i+1,l,e});
        b.half_edges.push_back({a+(j+1)%4,h+1+2*((j+3)%4),i,l+1,e});
    }
    pole_seam(b,f,algebra::Point(g.surfaces[d].p));
}
}

// Recognize the sum of a block and a sphere from the three expanded blocks, twelve edge cylinders and eight
// corner spheres, whatever their input order. One or both planar caps may get a cylindrical recess with an
// inscribed horn torus.
std::optional<BRep> round_plate(const std::vector<Operation>& ops) {
    constexpr std::size_t parts=3+12+8;
    if ((ops.size()!=parts+2 && ops.size()!=parts+4) || ops.front().kind!=OpKind::base) return {};
    const Coord r=ops.back().radius;
    constexpr auto limit=(std::numeric_limits<Coord>::max)()/8;
    if (r<=0 || r>limit) return {};
    Point low{limit,limit,limit},high{-limit,-limit,-limit};
    using Piece=std::tuple<Shape,Point,Point>;
    std::set<Piece> pieces;
    for (std::size_t j=0;j<parts;++j) {
        const auto& b=ops[j];
        if (j && b.kind!=OpKind::plus) return {};
        Point size{};
        if (b.shape==Shape::box) size=b.sizes;
        else if (b.radius!=r) return {};
        else if (b.shape==Shape::sphere) {
            for (int k=0;k<3;++k) {
                if (b.corner[k]<-limit || b.corner[k]>limit) return {};
                low[k]=std::min(low[k],b.corner[k]);
                high[k]=std::max(high[k],b.corner[k]);
            }
        } else if (b.shape==Shape::cyl) {
            if (b.axis<0 || b.axis>2 || b.direction!=axis(b.axis)) return {};
            size[b.axis]=b.length;
        } else return {};
        if (!pieces.emplace(b.shape,b.corner,size).second) return {};
    }
    Point size{},outer{},length{};
    for (int k=0;k<3;++k) {
        if (low[k]>=high[k]) return {};
        size[k]=high[k]-low[k];
        outer[k]=low[k]-r;
        length[k]=size[k]+2*r;
    }
    for (int k=0;k<3;++k) {
        auto p=low,m=size;
        p[k]-=r;
        m[k]+=2*r;
        if (!pieces.count({Shape::box,p,m})) return {};
    }
    for (int j=0;j<8;++j) {
        auto p=low;
        for (int k=0;k<3;++k) if (j&(1<<k)) p[k]=high[k];
        if (!pieces.count({Shape::sphere,p,Point{}})) return {};
        for (int k=0;k<3;++k) if (!(j&(1<<k))) {
            Point m{};
            m[k]=size[k];
            if (!pieces.count({Shape::cyl,p,m})) return {};
        }
    }
    // The full tori fit in the expanded block. One torus may not fill the hole on the opposite cap.
    if (size[2]<r) return {};
    std::map<int,Point> holes;
    auto count=(ops.size()-parts)/2;
    for (std::size_t j=parts+count;j<ops.size();++j) {
        auto& t=ops[j];
        if (t.kind!=OpKind::plus || t.shape!=Shape::torus || t.radius!=r || t.end_radius!=r ||
            compare(BigInt(t.angles[1])-t.angles[0],360000)) return {};
        auto p=t.corner;
        for (int k:{0,1}) if (p[k]<low[k]+2*r || p[k]>high[k]-2*r) return {};
        const int sense=p[2]==high[2]?1:-1;
        if ((sense<0 && p[2]!=low[2]) || !holes.emplace(sense,p).second) return {};
        auto past=[&](const Operation& b) {
            if (b.kind!=OpKind::min || b.shape!=Shape::cyl || b.direction!=axis(2) ||
                b.radius!=r || b.length<r || b.corner[0]!=p[0] || b.corner[1]!=p[1]) return false;
            return sense>0 ? b.corner[2]==p[2] : !compare(BigInt(b.corner[2])+b.length,p[2]);
        };
        if (std::none_of(ops.begin()+parts,ops.begin()+parts+count,past)) return {};
    }
    auto b=Block(r).make(outer,length);
    for (auto& [sense,p]:holes) funnel(b,p,r,sense);
    // Integrate per recess pi (r - sqrt(r²-z²))² for z from 0 to r.
    b.freeform->compute=[make=b.freeform->compute,r,n=int(count)](std::size_t bits) {
        auto hole=i::cylinder(r,r,bits)*5/3-i::torus(r,r,bits)/4;
        return make(bits)-hole*n;
    };
    return b;
}

std::optional<BRep> round_block(const std::vector<Operation>& ops) {
    if (ops.size() != 2 || ops[0].kind != OpKind::base || ops[0].shape != Shape::box ||
        ops[0].radius || !ops[0].profile.empty() || ops[1].kind != OpKind::fillet_all)
        return std::nullopt;
    return Block(ops[1].radius).make(ops[0].corner,ops[0].sizes);
}
}
