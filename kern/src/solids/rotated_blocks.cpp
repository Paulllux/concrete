// Rotated blocks: exact half-spaces with proven goniometry, cells, nodes and edges.
#include "telprofiel.h"
#include "solids/rotated_blocks.h"
#include "filtercontrole.h"
#include "solids/free.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace wkern::freeform {
namespace {
namespace i = algebra::volume;
using G = BigInt;
using Q = algebra::Fraction;
using V = std::array<G,3>;
using T = std::array<Id,3>;
using R = i::Series;
struct Refine {};

Q number(const std::string& s) {
    auto p = s.find_first_of("eE");
    auto digits = s.substr(0,p);
    std::int64_t e = p == s.npos ? 0 : std::stoi(s.substr(p+1));
    if ((p = digits.find('.')) != s.npos) {
        e -= std::int64_t(digits.size()-p-1);
        digits.erase(p,1);
    }
    if (e < -500 || e > 500) throw Unsupported("scale of the rotation");
    if (e >= 0) return G::read(digits.append(std::size_t(e),'0'));
    return {G::read(digits),G::read("1"+std::string(std::size_t(-e),'0'))};
}

// Reduction to [-pi/4, pi/4]. The absolute value of the next term bounds the remainder, also if the argument
// interval contains zero.
std::pair<R,R> trigonometry(const Q& degrees,const R& one) {
    const auto k = (degrees.t + 45*degrees.n).part_floor(90*degrees.n);
    const auto rest = degrees.t - 90*k*degrees.n;
    auto s = one.constant(0), c = one;
    if (rest.sign()) {
        auto x = (atan(one)*rest)/(45*degrees.n);
        auto m = -(x*x);
        auto a = s = x, b = one;
        for (int j = 2;; j += 2) {
            a = a*m/(j*(j+1));
            b = b*m/(j*(j-1));
            auto small = [](const R& r) {
                return r.c[0].l.bits() <= 2 && r.c[0].h.bits() <= 2;
            };
            if (small(a) && small(b)) {
                auto tail = one.constant({-3,3,G(1).shift(one.bits)});
                s = s+tail;
                c = c+tail;
                break;
            }
            s = s+a;
            c = c+b;
        }
    }
    switch (std::stoi((k%4).text())) {
        case -3: case 1: return {c,-s};
        case -2: case 2: return {-s,-c};
        case -1: case 3: return {-c,s};
        default: return {s,c};
    }
}

G dot(const V& a,const V& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

struct Rotation {
    R one;
    std::array<R,3> center, after;
    std::array<std::array<R,3>,3> column;
    std::size_t extra = 24;
    // A nested rotation is the product: first the inner one, then this one. Both at the same precision, so the
    // series compute together.
    Rotation(const Placement& rotate,Coord unit,std::size_t bits,const V& origin,std::size_t minimum=24) {
        if (!rotate.inner) { single(rotate,unit,bits,origin,minimum); return; }
        Placement outer=rotate;
        outer.inner=nullptr;
        Rotation in(*rotate.inner,unit,bits,V{},minimum),out(outer,unit,bits,origin,minimum);
        if (in.extra!=out.extra) {
            const auto e=(std::max)(in.extra,out.extra);
            in=Rotation(*rotate.inner,unit,bits,V{},e);
            out=Rotation(outer,unit,bits,origin,e);
        }
        one=out.one; extra=out.extra; center=in.center;
        for (int j=0;j<3;++j) {
            after[j]=out.after[j];
            for (int m=0;m<3;++m) after[j]=after[j]+out.column[m][j]*(in.after[m]-out.center[m]);
            for (int k=0;k<3;++k) {
                column[k][j]=out.column[0][j]*in.column[k][0];
                for (int m=1;m<3;++m) column[k][j]=column[k][j]+out.column[m][j]*in.column[k][m];
            }
        }
    }
    void single(const Placement& rotate,Coord unit,std::size_t bits,const V& origin,std::size_t minimum) {
        extra = minimum;
        auto& t = rotate.numbers;
        auto mm = G(unit)*1000;
        std::array<Q,3> axis, p, q;
        for (int k=0;k<3;++k) {
            axis[k] = number(t[k]);
            p[k] = number(t[k+4])*mm;
            q[k] = p[k]+number(t[k+7])*mm-origin[k];
            extra = (std::max)({extra,p[k].t.bits()+24,q[k].t.bits()+24});
        }
        one = R{bits+extra,{{}}};
        one = one.constant(1);
        auto r = [&](const Q& x) { return one.constant(i::bounds(x)); };
        // First scale the unnormalized direction to integers.
        V a;
        for (int k=0;k<3;++k) a[k] = axis[k].t*axis[(k+1)%3].n*axis[(k+2)%3].n;
        G norm = dot(a,a);
        if (!norm.sign()) throw std::invalid_argument("zero rotation axis");
        auto [s,c] = trigonometry(number(t[3]),one);
        auto length = root(one.constant(norm));
        // R = cI + (1-c)aa'/norm + [a]x sin/sqrt(norm).
        for (int k=0;k<3;++k) {
            int u=(k+1)%3, v=(k+2)%3;
            center[k] = r(p[k]);
            after[k] = r(q[k]);
            auto& n = column[k];
            n[k] = (1-c)*(a[k]*a[k])/norm+c;
            if (!a[u].sign() && !a[v].sign()) n[k] = one;
            n[u] = (1-c)*(a[k]*a[u])/norm + (s*a[v])/length;
            n[v] = (1-c)*(a[k]*a[v])/norm - (s*a[u])/length;
        }
    }
};

struct FaceData {
    V n;
    G d;
    bool exact = true;
    unsigned uncertain = 0;
    std::array<double,4> fast{};
    // The equation can still be exact in a particular point. On the rotation axis, for example, all terms with
    // sine and cosine vanish.
    bool fixed(const V& x) const {
        if (uncertain&8) return false;
        for (int j=0;j<3;++j) if ((uncertain&(1u<<j)) && x[j].sign()) return false;
        return true;
    }
};

V cross(const V& a,const V& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
G det(const V& a,const V& b,const V& c) { return dot(a,cross(b,c)); }

// The fixed names of two faces index their intersection line. Also check all nominal coefficients. The
// enclosure stays that of the current chart. So another grid or a moved face is safe.
struct Pair {
    Id i=none,j=none;
    V n,m,direction,moment;
    G d,e;
};
const Pair& intersection_line(Id i,Id j,const FaceData& a,const FaceData& b) {
    static thread_local std::array<std::unique_ptr<Pair>,256> pairs;
    auto& p=pairs[(std::size_t(j)*(j-1)/2+i)%pairs.size()];
    if (!p) p=std::make_unique<Pair>();
    auto equal=[](const V& x,const V& y) {
        return !compare(x[0],y[0]) && !compare(x[1],y[1]) && !compare(x[2],y[2]);
    };
    if (p->i!=i || p->j!=j || !equal(p->n,a.n) || !equal(p->m,b.n)) {
        p->i=i; p->j=j;
        p->n=a.n; p->m=b.n;
        p->direction=cross(a.n,b.n);
    } else if (!compare(p->d,a.d) && !compare(p->e,b.d)) return *p;
    p->d=a.d; p->e=b.d;
    for (int k=0;k<3;++k) p->moment[k]=a.d*b.n[k]-b.d*a.n[k];
    return *p;
}

struct PointRecord {
    T base;
    V x;
    G w;
    bool exact;
    // Signs not computed are 2. The sign is that of n.X-d.
    std::vector<signed char> sign;
    std::array<double,4> fast{};
};

struct Chart {
    const std::vector<Operation>& ops;
    V origin;
    std::vector<FaceData> face;
    std::vector<Id> ordinal;
    std::vector<int> direction;
    std::size_t bits;
    G D, dw, dx, side_error;
    double side_margin;

    Chart(const std::vector<Operation>& input,std::size_t p)
        : ops(input), face(6*ops.size()), ordinal(face.size()), direction(face.size(),1),
          bits(p), D(G(1).shift(p)) {
        for (int j=0;j<3;++j) origin[j] = G(ops[0].corner[j])+ops[0].sizes[j]/2;
        // Take a rotation center on the grid as local origin. Shared vertices and edges on the axis thus keep
        // their zero coordinates.
        for (const auto& op:ops) if (op.rotation) {
            const auto& t=op.rotation->numbers;
            V o;
            bool whole=true;
            for (int j=0;j<3;++j) {
                auto a=(number(t[j+4])+number(t[j+7]))*(G(op.unit)*1000);
                whole &= a.n.bits()==1;
                o[j]=a.t;
            }
            if (whole) { origin=std::move(o); break; }
        }
        for (Id j=0;j<ops.size();++j) faces(j);
        std::iota(ordinal.begin(),ordinal.end(),Id(0));
        std::size_t length = p;
        for (Id j=0;j<face.size();++j) {
            auto& f=face[j];
            f.fast={f.n[0].approximation(),f.n[1].approximation(),f.n[2].approximation(),f.d.approximation()};
            length = (std::max)(length,face[j].d.bits());
            for (Id k=0;k<j;++k) if (ordinal[k]==k) {
                if (auto z = together(j,k)) {
                    ordinal[j] = k;
                    direction[j] = z;
                    break;
                }
            }
        }
        // |n_i| <= D and |d| <= L = 2^length. Every number differs by at most one from its integer approximation.
        // In a determinant of order m telescoping gives at most m! m terms per product.
        dw = G(18).shift(2*p);
        dx = G(18).shift(p+length);
        side_error = G(96).shift(2*p+length);
        // At 224 bits the homogeneous point vector of three planes usually already has more than 672 bits.
        // Scale all four components and the absolute side error by the same positive power of two.
        side_margin=side_error.approximation()*0x1p-512;
    }

    int together(Id a,Id b) const {
        auto& A = face[a]; auto& B = face[b];
        if (A.exact && B.exact) {
            int z = dot(A.n,B.n).sign();
            if (!z || compare(A.d,z*B.d)) return 0;
            for (int k=0;k<3;++k) if (compare(A.n[k],z*B.n[k])) return 0;
            return z;
        }
        auto& x = ops[a/6]; auto& y = ops[b/6];
        auto k = (a%6)/2;
        if (k != (b%6)/2 || !x.rotation || !y.rotation || !(*x.rotation==*y.rotation))
            return 0;
        return !compare(G(x.corner[k])+(a%2?x.sizes[k]:0),G(y.corner[k])+(b%2?y.sizes[k]:0));
    }

    void faces(Id op) {
        const auto& b = ops[op];
        if (!b.rotation) {
            for (int j=0;j<6;++j) {
                auto& f = face[op*6+j];
                f.n[j/2] = D;
                f.d = (G(b.corner[j/2])-origin[j/2]+(j%2?b.sizes[j/2]:0)).shift(bits);
            }
            return;
        }
        Rotation rot(*b.rotation,b.unit,bits,origin);
        const auto extra=rot.extra;
        for (int k=0;k<3;++k) {
            const auto& n=rot.column[k];
            auto d = rot.one.constant(b.corner[k])-rot.center[k];
            for (int h=0;h<3;++h) d = d+n[h]*rot.after[h];
            for (int j=0;j<2;++j) {
                auto& f = face[op*6+2*k+j];
                auto take = [&](const R& x,int index) {
                    const auto& m = x.c[0];
                    auto low = m.l.right_floor(extra);
                    auto high = -(-m.h).right_floor(extra);
                    if (compare(low,high)) {
                        f.exact = false;
                        f.uncertain |= 1u<<index;
                        if (compare(high-low,2)>0) throw Refine{};
                    }
                    return (low+high).right_floor(1);
                };
                for (int h=0;h<3;++h) {
                    auto y = take(n[h],h);
                    f.n[h] = compare(y,D)>0 ? D : compare(y,-D)<0 ? -D : y;
                }
                f.d = take(j ? d+b.sizes[k] : d,3);
            }
        }
    }

    PointRecord point(T base) const {
        auto& a = face[base[0]]; auto& b = face[base[1]]; auto& c = face[base[2]];
        auto& line=intersection_line(base[0],base[1],a,b);
        PointRecord p{base,cross(line.moment,c.n),dot(line.direction,c.n),a.exact && b.exact && c.exact,
            std::vector<signed char>(face.size(),2)};
        if (!p.w.sign() || (!p.exact && compare(absolute(p.w),dw)<=0)) throw Refine{};
        for (int j=0;j<3;++j) {
            p.x[j] += line.direction[j]*c.d;
            if (p.w.sign()<0) p.x[j] = -p.x[j];
        }
        if (p.w.sign()<0) p.w = -p.w;
        p.fast={p.x[0].approximation()*0x1p-512,p.x[1].approximation()*0x1p-512,
                p.x[2].approximation()*0x1p-512,p.w.approximation()*0x1p-512};
        if (!p.exact) p.exact=a.fixed(p.x) && b.fixed(p.x) && c.fixed(p.x);
        for (Id j:base) p.sign[j] = 0;
        return p;
    }

    int sign(PointRecord& p,Id d) const {
        if (p.sign[d]!=2) return p.sign[d];
        auto& f = face[d];
        auto s=frans::kernel::plane(p.fast.data(),p.fast[3],f.fast.data(),f.fast[3],0,false,side_margin);
        if (s.sign!=2) {
            WK_EXACT(s.sign,(dot(f.n,p.x)-f.d*p.w).sign());
            WK_COUNT(block,semi);
            p.sign[d]=static_cast<signed char>(s.sign);
            return s.sign;
        }
        WK_COUNT(block,integer);
        G x = dot(f.n,p.x)-f.d*p.w;
        if (compare(absolute(x),side_error)<=0 && !(p.exact && f.fixed(p.x))) throw Refine{};
        p.sign[d] = static_cast<signed char>(x.sign());
        return x.sign();
    }
};

struct GridCell {
    std::vector<Id> ring;
    std::vector<signed char> side;
};

struct Partition {
    const Chart& k;
    BRep b;
    std::map<T,Id> index;
    std::vector<PointRecord> points;
    std::vector<Id> provenance;
    std::map<std::array<Id,2>,Id> loose;

    explicit Partition(const Chart& chart) : k(chart) { points.reserve(64); }

    Id point(T faces) {
        std::stable_sort(faces.begin(),faces.end());
        auto [it,created] = index.emplace(faces,Id(points.size()));
        if (!created) return it->second;
        auto p = k.point(faces);
        if (p.exact) for (Id j=0;j<points.size();++j) {
            auto& q = points[j];
            if (!q.exact) continue;
            bool equal = true;
            for (int a=0;a<3 && equal;++a) {
                auto s=frans::kernel::along(p.fast[a],p.fast[3],q.fast[a],q.fast[3]);
                if (s.sign!=2) {
                    WK_EXACT(s.sign,(p.x[a]*q.w-q.x[a]*p.w).sign());
                    WK_COUNT(block_equal,semi);
                    equal=false;
                    break;
                }
                WK_COUNT(block_equal,integer);
                equal = !compare(p.x[a]*q.w,q.x[a]*p.w);
            }
            if (equal) {
                for (Id f:faces) q.sign[f]=0;
                return it->second = j;
            }
        }
        points.push_back(std::move(p));
        return it->second;
    }

    // Clip along all planes, including their extensions. Then two neighboring cells on a continuous side get
    // exactly the same part edges.
    void clip(std::vector<GridCell>& cells,Id f,Id d) {
        auto n = cells.size();
        for (std::size_t j=0;j<n;++j) {
            auto& c = cells[j];
            bool plus=false,min=false;
            for (auto v:c.ring) {
                int s = k.sign(points[v],d);
                plus |= s>0; min |= s<0;
            }
            if (!plus || !min) {
                if (!plus && !min) throw Unsupported("duplicate face");
                c.side[d] = plus ? 1 : -1;
                continue;
            }
            GridCell r{{},c.side};
            std::vector<Id> left;
            Id x = c.ring.back();
            for (auto y:c.ring) {
                auto& a = points[x]; auto& z = points[y];
                int sx=a.sign[d], sy=z.sign[d];
                if (sx*sy<0) {
                    // The end points share the supporting face f and the limiter h of this straight edge.
                    Id h=0;
                    while (h<a.sign.size() && (h==f || a.sign[h] || z.sign[h])) ++h;
                    if (h==a.sign.size()) throw std::logic_error("edge without bounding face");
                    Id m=point({f,h,d});
                    left.push_back(m);
                    r.ring.push_back(m);
                }
                if (sy<=0) left.push_back(y);
                if (sy>=0) r.ring.push_back(y);
                x=y;
            }
            c.ring=std::move(left);
            c.side[d]=-1;
            r.side[d]=1;
            cells.push_back(std::move(r));
        }
    }

    void bound(Id source,const GridCell& c) {
        Id f=k.ordinal[source];
        bool left=false,right=false;
        bool left_part=true,right_part=true;
        OpKind kind=OpKind::base;
        for (Id j=0;j<k.ops.size();++j) {
            bool l=true,r=true;
            Id side=none;
            for (Id a=6*j;a<6*j+6;++a) {
                auto z=k.direction[a]*(a%2?1:-1);
                if (k.ordinal[a]==f) {
                    side=a;
                    l &= z>0; r &= z<0;
                } else if (z*c.side[k.ordinal[a]]>0) {
                    l=r=false;
                    break;
                }
            }
            // One owner for fully or partly coincident faces.
            if (side<source && (l||r)) return;
            // First the intersection on each side, then the outer operation.
            if (k.ops[j].kind!=OpKind::section) {
                kind=k.ops[j].kind;
                left_part=right_part=true;
            }
            left_part&=l; right_part&=r;
            if (j+1<k.ops.size() && k.ops[j+1].kind==OpKind::section) continue;
            switch (kind) {
                case OpKind::base: case OpKind::plus: left|=left_part; right|=right_part; break;
                case OpKind::min: left&=!left_part; right&=!right_part; break;
                case OpKind::cut: left&=left_part; right&=right_part; break;
                default: throw std::logic_error("unknown block operation");
            }
        }
        if (left==right) return;
        int sense=left?1:-1;
        Id v=Id(b.faces.size()), l=Id(b.loops.size()), start=Id(b.half_edges.size());
        b.faces.push_back({{-1,0,{},{},f},sense,none,{l}});
        provenance.push_back(source);
        b.loops.push_back({start,v});
        Id n=Id(c.ring.size());
        auto op = [&](Id j) { return c.ring[sense==k.direction[source] ? j%n : (n-j)%n]; };
        for (Id j=0;j<n;++j) {
            Id x=op(j), y=op(j+1), h=start+j;
            b.half_edges.push_back({x,start+(j+1)%n,none,l,none});
            auto it=loose.find({y,x});
            if (it==loose.end()) {
                if (!loose.emplace(std::array<Id,2>{x,y},h).second)
                    throw Unsupported("multiple block edge");
            } else {
                Id t=it->second, e=Id(b.edges.size());
                loose.erase(it);
                b.edges.push_back({x,y,h,t,{-1}});
                b.half_edges[t].opposite=h;
                b.half_edges[h].opposite=t;
                b.half_edges[t].edge=b.half_edges[h].edge=e;
            }
        }
    }

    void divide(Id source) {
        Id op=source/6, axis=(source%6)/2, f=k.ordinal[source];
        Id u=6*op+2*((axis+1)%3), v=6*op+2*((axis+2)%3);
        GridCell c{{},std::vector<signed char>(k.face.size(),2)};
        for (int a:{0,1,3,2})
            c.ring.push_back(point({f,k.ordinal[u+(a&1)],k.ordinal[v+(a>>1)]}));
        for (Id a=6*op;a<6*op+6;++a)
            c.side[k.ordinal[a]]=static_cast<signed char>(a==source?0:k.direction[a]*(a%2?-1:1));
        std::vector<GridCell> cells;
        cells.push_back(std::move(c));
        for (Id j=0;j<k.face.size();++j)
            if (k.ordinal[j]==j && cells.front().side[j]==2) clip(cells,f,j);
        for (auto& grid_cell:cells) bound(source,grid_cell);
    }

    std::vector<T> close() {
        for (Id d=0;d<k.face.size();++d) divide(d);
        if (!loose.empty()) throw std::logic_error("open polyhedron");
        auto& h=b.half_edges;
        std::vector<bool> visited(h.size());
        std::vector<T> list;
        for (Id j=0;j<h.size();++j) if (!visited[j]) {
            Id a=j, x=h[j].begin;
            do {
                if (visited[a] || h[a].begin!=x) throw std::logic_error("broken node fan");
                visited[a]=true;
                h[a].begin=Id(list.size());
                a=h[h[a].opposite].next;
            } while (a!=j);
            list.push_back(points[x].base);
        }
        for (auto& e:b.edges) {
            e.a=h[e.forward].begin;
            e.b=h[e.back].begin;
        }
        for (Id j=0;j<b.faces.size();++j) if (b.faces[j].shell==none) {
            Id s=Id(b.shells.size());
            auto& row=b.shells.emplace_back().faces;
            b.faces[j].shell=s;
            row.push_back(j);
            for (std::size_t m=0;m<row.size();++m) {
                Id start=b.loops[b.faces[row[m]].loops[0]].begin, a=start;
                do {
                    Id t=b.loops[h[h[a].opposite].loop].face;
                    if (b.faces[t].shell==none) {
                        b.faces[t].shell=s;
                        row.push_back(t);
                    }
                    a=h[a].next;
                } while (a!=start);
            }
        }
        return list;
    }
};

// Project the exact triple intersections onto one fine grid for all determinant products. The error is the
// radius of the coordinate interval, in units of this grid.
struct Grid {
    std::vector<V> x;
    G error, maximum;
    std::size_t p;
    V origin;

    Grid(const Chart& k,const Polytope& poly,std::size_t bits,const Partition* source=nullptr)
        : p(bits), origin(k.origin) {
        x.reserve(poly.knots.size());
        for (auto base:poly.knots) {
            if (source) append(k,source->points[source->index.at(base)]);
            else append(k,k.point(base));
        }
    }

    void append(const Chart& k,const PointRecord& q) {
        auto& a=x.emplace_back();
        G m;
        bool whole=true;
        for (int j=0;j<3;++j) {
            auto t=q.x[j].shift(p);
            a[j]=t.part_floor(q.w);
            if (q.exact && compare(a[j]*q.w,t)) whole=false;
            if (compare(absolute(a[j]),m)>0) m=absolute(a[j]);
        }
        // |(X+dX)/(W+dW) - X/W| <= (|dX|+|X/W||dW|)/(W-|dW|).
        G r=q.exact ? (whole?0:1) :
            2+(k.dx.shift(p)+(m+1)*k.dw)/(q.w-k.dw);
        if (compare(r,error)>0) error=r;
        if (compare(m,maximum)>0) maximum=m;
    }

    i::Bounds flux(const std::vector<T>& loops) const {
        G six;
        for (const auto& t:loops) six += det(x[t[0]],x[t[1]],x[t[2]]);
        auto m=maximum+error;
        auto e=18*G(std::int64_t(loops.size()))*error*m*m;
        return {six-e,six+e,G(6).shift(3*p)};
    }

    Mesh mesh(const std::vector<T>& loops) const {
        Mesh n;
        n.samples.resize(x.size());
        n.triangles=loops;
        G d=G(1).shift(p);
        std::vector<Id> row(x.size());
        std::iota(row.begin(),row.end(),Id(0));
        for (int j=0;j<3;++j) {
            auto o=origin[j].shift(p);
            std::stable_sort(row.begin(),row.end(),[&](Id a,Id b) {
                return compare(x[a][j],x[b][j])<0;
            });
            // Separate positions on thin strips stay distinguishable in the display after the unit conversion
            // too.
            Id previous=none;
            for (Id a:row) {
                double y=round_off(o+x[a][j],d);
                if (previous!=none) {
                    double z=n.samples[previous][j];
                    if (!compare(x[a][j],x[previous][j])) y=z;
                    else for (int i=0;i<3;++i) {
                        z=std::nextafter(z,INFINITY);
                        y=(std::max)(y,z);
                    }
                }
                n.samples[a][j]=y;
                previous=a;
            }
        }
        return n;
    }
};

struct LocalEdge {
    std::vector<T> triangles;
    Grid grid;
    std::size_t work_bits;

    LocalEdge(const Chart& k,const Polytope& poly,Partition& slices)
        : grid(k,poly,k.bits-96,&slices), work_bits(k.bits) {
        auto& b=slices.b;
        const auto& h=b.half_edges;
        for (auto& s:b.shells) {
            std::vector<T> row;
            for (Id f:s.faces) {
                const auto a=b.loops[b.faces[f].loops[0]].begin;
                auto j=h[a].next;
                while (h[j].next!=a) {
                    row.push_back({h[a].begin,h[j].begin,h[h[j].next].begin});
                    j=h[j].next;
                }
            }
            auto v=grid.flux(row);
            if (v.low.sign()<=0 && v.high.sign()>=0) throw Refine{};
            s.cavity=v.high.sign()<0;
            triangles.insert(triangles.end(),row.begin(),row.end());
        }
    }

    i::Bounds volume(const Polytope& poly,std::size_t bits) const {
        if (bits<=grid.p) return grid.flux(triangles);
        try {
            Chart k(poly.ops,(std::max)(work_bits,bits+96));
            return Grid(k,poly,bits).flux(triangles);
        } catch (const Refine&) {
            throw Unsupported("refinement of rotated faces");
        }
    }
};
}

std::array<algebra::volume::Bounds,12> motion(const Placement& rotate,
    Coord unit,std::size_t bits) {
    Rotation r(rotate,unit,bits,{});
    std::array<i::Bounds,12> m;
    auto take = [&](const R& x) -> i::Bounds {
        const auto& b=x.c[0];
        return {b.l.right_floor(r.extra),-(-b.h).right_floor(r.extra),G(1).shift(bits)};
    };
    for (int j=0;j<3;++j) {
        auto t=r.after[j];
        for (int k=0;k<3;++k) {
            m[4*j+k]=take(r.column[k][j]);
            t=t-r.column[k][j]*r.center[k];
        }
        m[4*j+3]=take(t);
    }
    return m;
}

std::optional<BRep> rotated_block(const std::vector<Operation>& ops) {
    if (ops.empty() || ops[0].kind!=OpKind::base) return std::nullopt;
    for (std::size_t j=0;j<ops.size();++j) {
        auto& op=ops[j];
        if (op.shape!=Shape::box || op.radius || !op.profile.empty() ||
            (j && op.kind!=OpKind::plus && op.kind!=OpKind::min && op.kind!=OpKind::cut &&
             op.kind!=OpKind::section))
            return std::nullopt;
        if (op.unit!=ops[0].unit || op.unit<=0)
            throw std::invalid_argument("unequal units for blocks");
        for (auto m:op.sizes) if (m<=0) throw std::invalid_argument("invalid block size");
    }
    for (std::size_t bits=224;bits<=1792;bits*=2) try {
        Chart chart(ops,bits);
        Partition slices(chart);
        auto poly=std::make_shared<Polytope>();
        poly->ops=ops;
        poly->knots=slices.close();
        poly->provenance=std::move(slices.provenance);
        auto edge=std::make_shared<LocalEdge>(chart,*poly,slices);
        auto g=std::make_shared<Geometry>();
        g->unit=ops[0].unit;
        g->polytope=poly;
        g->compute=[edge,poly](std::size_t p) { return edge->volume(*poly,p); };
        g->mesh=[edge](const BRep&) { return edge->grid.mesh(edge->triangles); };
        slices.b.freeform=std::move(g);
        return std::move(slices.b);
    } catch (const Refine&) {}
    throw Unsupported("undecided position of rotated faces");
}

std::size_t poly_knots(const BRep& b) { return b.freeform->polytope->knots.size(); }

void polytope_names(const BRep& b,Names& names) {
    auto& p=*b.freeform->polytope;
    names.faces.clear();
    for (Id j:p.provenance) {
        names.faces.push_back(std::to_string(j/6)+(j%2?":box+":":box-")+"xyz"[(j%6)/2]);
    }
    auto face=[&](Id h) { return b.loops[b.half_edges[h].loop].face; };
    std::map<std::string,std::vector<Id>> groups;
    for (Id j=0;j<b.edges.size();++j) {
        auto& e=b.edges[j];
        auto a=names.faces[face(e.forward)], c=names.faces[face(e.back)];
        if (c<a) std::swap(a,c);
        groups[a+"|"+c].push_back(j);
    }
    // The three determining planes of each end point stay the same when stretching, as long as the same faces
    // bound each other.
    auto key=[&](Id j) {
        auto& e=b.edges[j];
        auto a=p.knots[e.a], c=p.knots[e.b];
        if (c<a) std::swap(a,c);
        return std::pair{a,c};
    };
    names.edges.resize(b.edges.size());
    for (auto& [name,row]:groups) {
        std::stable_sort(row.begin(),row.end(),[&](Id a,Id c) {return key(a)<key(c);});
        for (Id j=0;j<row.size();++j)
            names.edges[row[j]]=row.size()==1 ? name : name+"#"+std::to_string(j+1);
    }
}

std::string check_polytope(const BRep& b) {
    auto& p=*b.freeform->polytope;
    auto& h=b.half_edges;
    if (p.provenance.size()!=b.faces.size()) return "provenance of polyhedron side";
    if (b.edges.size()*2!=h.size()) return "number of polyhedron edges";
    std::vector<bool> visited(h.size()),loop(b.loops.size()),point(p.knots.size()),face(b.faces.size());
    for (Id j=0;j<b.edges.size();++j) {
        auto& e=b.edges[j];
        if (e.a>=point.size() || e.b>=point.size() || e.a==e.b ||
            e.forward>=h.size() || e.back>=h.size() ||
            h[e.forward].begin!=e.a || h[e.back].begin!=e.b ||
            h[e.forward].opposite!=e.back || h[e.back].opposite!=e.forward ||
            h[e.forward].edge!=j || h[e.back].edge!=j) return "polyhedron edge";
    }
    std::optional<Chart> validation;
    for (Id s=0;s<b.shells.size();++s) {
        if (b.shells[s].faces.empty()) return "polyhedron shell without faces";
        for (Id f:b.shells[s].faces) {
            if (f>=face.size() || face[f]) return "polyhedron shell";
            face[f]=true;
            auto& v=b.faces[f];
            Id d=v.surface.definition;
            if (d>=6*p.ops.size() || v.shell!=s || v.loops.size()!=1 ||
                (v.sense!=1 && v.sense!=-1)) return "polyhedron surface";
            Id l=v.loops[0];
            if (l>=loop.size() || loop[l] || b.loops[l].face!=f) return "polyhedron loop";
            loop[l]=true;
            Id start=b.loops[l].begin, a=start, count=0;
            do {
                if (a>=h.size() || visited[a] || h[a].loop!=l) return "polyhedron loop";
                visited[a]=true;
                Id j=h[a].begin, n=h[a].next;
                if (j>=point.size() || n>=h.size() || h[n].begin!=h[h[a].opposite].begin)
                    return "open polyhedron loop";
                point[j]=true;
                auto& t=p.knots[j];
                if (std::find(t.begin(),t.end(),d)==t.end()) {
                    // A fourth plane through an exact node.
                    if (!validation) validation.emplace(p.ops,224);
                    auto q=validation->point(t);
                    if (validation->sign(q,d)) return "node off the polyhedron";
                }
                ++count;
                a=n;
            } while (a!=start);
            if (count<3) return "short polyhedron loop";
        }
    }
    for (auto row:{&visited,&loop,&point,&face})
        if (std::find(row->begin(),row->end(),false)!=row->end()) return "loose part of polyhedron";
    return {};
}
}
