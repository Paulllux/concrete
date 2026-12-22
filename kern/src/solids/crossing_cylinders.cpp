// Two cylinders with skew axes: exact B-rep, volume and mesh in the cross chart.
#include "solids/crossing_cylinders.h"
#include "core/mesh_settings.h"
#include "solids/free.h"
#include "solids/disk_integrals.h"
#include "solids/arc_flux.h"
#include "solids/cut_edges.h"
#include "solids/cross_chart.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include "core/libm.h"

namespace wkern::freeform {
namespace {
using namespace cross_face;

// Inside an open strip the rectangle corners and all intersection points are affine in a=sqrt(A), b=sqrt(B).
// For the sphere h=sqrt(A-B) is added.
struct L {
    Q k,a,b,h;
};
L operator+(const L& x,const L& y) { return {x.k+y.k,x.a+y.a,x.b+y.b,x.h+y.h}; }
L operator-(const L& x,const L& y) { return {x.k-y.k,x.a-y.a,x.b-y.b,x.h-y.h}; }
L operator*(const L& x,const Q& y) { return {x.k*y,x.a*y,x.b*y,x.h*y}; }
struct T { L y,z; int pairing=-1; unsigned mask=0; };
struct Piece { T p,q; Id surface; int sense; bool arc=false; };
struct Slice {
    X x;
    Q w; // common root on the separating plane
    struct Value { Q k,m; }; // k + m sqrt(w)
    Value place,a,b,h;
    struct Node { Value y,z; Id index; unsigned mask=0; };
    int rank=0;
    std::array<unsigned,64> mask{};
    std::vector<Node> knots;
};
using W=Slice::Value;
W operator+(const W& a,const W& b) { return {a.k+b.k,a.m+b.m}; }
W operator-(const W& a,const W& b) { return {a.k-b.k,a.m-b.m}; }
W operator*(const W& a,const Q& s) { return {a.k*s,a.m*s}; }
int sign(W a,const Q& w) {
    int k=a.k.sign(),m=a.m.sign();
    if (!m || m==k) return k;
    if (!k) return m;
    return k*compare(kw(a.k),kw(a.m)*w);
}
W fill(const Slice& s,const L& x) { return W{x.k,0}+s.a*x.a+s.b*x.b+s.h*x.h; }
void root(Slice& s,W& v,const Q& w) {
    if (w.sign()<=0) return;
    if (w.rational()) {
        Q a=Q::root(w.fraction());
        if (a.rational()) { v.k=a; return; }
    }
    if (s.w.sign() && compare(s.w,w)) throw std::logic_error("independent boundary roots");
    s.w=w; v.m=1;
}
Slice bound(const Base& f,Q x) {
    Slice s{};
    s.x=x.real(); s.place.k=x;
    auto A=f.A(x),B=f.B(x);
    auto width=[&](W& t,const Q& q) {
        if (f.orthogonal && q.rational() && q.sign()>0) t.k=Q::root(q.fraction());
        else root(s,t,q);
    };
    width(s.a,A); width(s.b,B);
    if (f.sphere && B.sign()>=0) root(s,s.h,A-B);
    return s;
}

// At a cap change x is the already isolated parameter, x²=w. If all coefficients are linear in w, the other
// coordinates can be stored directly as cubic polynomials in x.
std::optional<algebra::Point> cap_node(const Slice& s,const V& a,const V& b) {
    std::array<std::array<algebra::Fraction,4>,3> c;
    Z d=1;
    for (int j=0;j<3;++j) {
        auto& v=c[j];
        if (!a[j].linear(s.w,v[0],v[2]) || !b[j].linear(s.w,v[1],v[3])) return {};
        for (auto& k:v) if (k.n.bits()>1 && compare(k.n,d))
            d=(d/gcd(d,k.n))*k.n;
    }
    std::array<Poly,3> row;
    int sense=s.place.m.sign();
    for (int j=0;j<3;++j) {
        std::vector<Z> v;
        for (auto& k:c[j]) v.push_back(k.sign() ? k.t*(d/k.n):Z(0));
        if (sense<0) { v[1]=-v[1]; v[3]=-v[3]; }
        row[j]=Poly(std::move(v));
    }
    return algebra::Point(s.x,std::move(row),d);
}
algebra::Point node(const Base& f,const Slice& s,W y,W z) {
    V a,b;
    for (int j=0;j<3;++j) {
        auto t=W{f.o[j],0}+s.place*f.ex[j]+y*f.ey[j]+z*f.ez[j];
        a[j]=std::move(t.k); b[j]=std::move(t.m);
    }
    if (f.trim && s.place.m.sign()) if (auto p=cap_node(s,a,b)) return *p;
    return radical_point(std::move(a),std::move(b),s.w);
}
Id set(BRep& b,const Base& f,Slice& s,const T& a) {
    unsigned m=a.pairing<0?0:s.mask[a.pairing];
    if (m) for (auto& k:s.knots) if (k.mask==m) return k.index;
    W y=fill(s,a.y),z=fill(s,a.z);
    if (!m) for (auto& k:s.knots)
        if (!sign(y-k.y,s.w) && !sign(z-k.z,s.w)) return k.index;
    Id j=Id(b.freeform->knots.size());
    b.freeform->knots.push_back(node(f,s,y,z));
    s.knots.push_back({y,z,j,m});
    return j;
}

struct Line { Q y,z; L d; Id surface; }; // y*Y+z*Z <= d
using Lines=std::array<Line,8>;
Lines lines(const Base& f) {
    const L a{0,1},b{0,0,1};
    return {Line{0,-1,a,0},Line{0,1,a,0},Line{-1,-f.c,{-f.l},1},Line{1,f.c,{f.h},2},
            Line{-1,0,b,3},Line{1,0,b,3},Line{-f.c,-1,{-f.L},4},Line{f.c,1,{f.H},5}};
}
Q det(const Line& a,const Line& b) { return a.y*b.z-a.z*b.y; }
T cut(const Line& a,const Line& b) {
    auto w=Q(1)/det(a,b);
    return {(a.d*b.z-b.d*a.z)*w,(b.d*a.y-a.d*b.y)*w};
}
L distance(const T& t,const Line& l) { return t.y*l.y+t.z*l.z-l.d; }

// Three limiters u,v,j touch when
//   det(u,v)d_j + det(v,j)d_u + det(j,u)d_v = 0.
// For equal widths this is K+H a. Sort the changes once in a. In every strip the sign then follows from two
// integer ranks.
struct Swaps {
    struct Test {
        int begin=0, slope=0, rank=0;
        int sign(int r) const { return slope ? slope*((r>rank)-(r<rank)) : begin; }
    };
    Lines line;
    std::array<std::array<int,8>,8> direction{};
    std::array<std::array<Test,8>,64> test{};
    std::array<std::optional<T>,64> slices;
    static int pairing(int u,int v) { return 8*std::min(u,v)+std::max(u,v); }
    // Two bits per line encode + or -. On the line both are off.
    unsigned mask(int p,int r) const {
        unsigned m=0;
        for (int j=0;j<8;++j) {
            int s=test[p][j].sign(r);
            if (s) m|=1u<<(s>0?j:8+j);
        }
        return m;
    }
    T intersection_point(int u,int v,int r) {
        auto p=pairing(u,v);
        if (!slices[p]) slices[p]=cut(line[u],line[v]);
        auto t=*slices[p];
        t.pairing=p;
        t.mask=mask(p,r);
        return t;
    }

    Swaps(const Base& f,std::vector<Slice>& z) : line(lines(f)) {
        Q d[8][8];
        for (int u=0;u<8;++u) for (int v=0;v<u;++v) {
            d[u][v]=det(line[u],line[v]);
            d[v][u]=-d[u][v];
            direction[u][v]=d[u][v].sign();
            direction[v][u]=-direction[u][v];
        }
        struct Transition { Q a; int u,v,j,slope; };
        std::vector<Transition> row;
        auto fill=[&](int u,int v,int j,int k,int h,int rank) {
            auto set=[&](int a,int b,int c) {
                int s=-direction[a][b];
                test[pairing(a,b)][c]={s*k,s*h,rank};
            };
            set(u,v,j); set(v,j,u); set(j,u,v);
        };
        for (int u=0;u<8;++u) for (int v=0;v<u;++v) for (int j=0;j<v;++j) {
            auto k=d[u][v]*line[j].d.k+d[v][j]*line[u].d.k+d[j][u]*line[v].d.k;
            auto h=(j%4<2?d[u][v]:Q(0))+(u%4<2?d[v][j]:Q(0))+(v%4<2?d[j][u]:Q(0));
            int a=k.sign(),b=h.sign();
            if (!a || !b || a==b || (k+h*f.R).sign()==a) {
                fill(u,v,j,a,a?0:b,0);
            } else row.push_back({-k/h,u,v,j,b});
        }
        std::stable_sort(row.begin(),row.end(),[](auto& a,auto& b){return compare(a.a,b.a)<0;});
        std::vector<Q> levels;
        for (auto& t:row) {
            if (levels.empty() || compare(levels.back(),t.a)) levels.push_back(t.a);
            fill(t.u,t.v,t.j,0,t.slope,2*int(levels.size()));
        }
        for (int j=0;j<int(levels.size());++j) {
            int r=2*j+2;
            bool active=false;
            for (auto& t:row) {
                auto p=pairing(t.u,t.v);
                if (direction[t.u][t.v] && test[p][t.j].rank==r && !(mask(p,r)&255)) {
                    active=true;
                    break;
                }
            }
            if (!active) continue;
            const auto& a=levels[j];
            for (int sense:{-1,1}) {
                Slice s{};
                s.rank=r;
                s.a.k=s.b.k=a;
                root(s,s.place,kw(f.R)-kw(a));
                s.place=s.place*sense;
                if (s.place.m.sign()) {
                    auto x=square_root(s.w.real());
                    s.x=sense<0 ? -x:x;
                } else s.x=s.place.k.real();
                z.push_back(std::move(s));
            }
        }
        for (auto& s:z) for (int p=0;p<64;++p) s.mask[p]=mask(p,s.rank);
    }
};


// With perpendicular axes the common rectangle is the product of two intervals. A cap enters or leaves at
// |cap|=a or |cap|=b. Split before taking the sign in an open strip.
void cap_swaps(const Base& f,std::vector<Slice>& z) {
    auto append=[&](const Q& t,const Q& radius,const Q& axis) {
        auto w=kw(radius)-kw(t);
        if (w.sign()<0) return;
        if (!w.rational()) throw CapSlice();
        auto x=Q::root(w.fraction());
        for (auto k:{axis-x,axis+x})
            if (f.A(k).sign()>=0 && f.B(k).sign()>=0) z.push_back(bound(f,k));
    };
    for (auto t:{f.L,f.H}) append(t,f.R,0);
    for (auto t:{f.l,f.h}) append(t,f.r,f.d);
}
// Integrate the field (0,y,z)/2 in the cross chart. The directed boundary p -> q contributes det(p,q)/(2 sin γ)
// per unit x. Order the coefficients as 1, a, b, ab, a², b².
using StepSurface=std::array<Q,6>;
void tally(StepSurface& o,const T& p,const T& q) {
    auto product=[&](const L& x,const L& y,int sense) {
        o[0]=o[0]+x.k*y.k*sense;
        o[1]=o[1]+(x.k*y.a+y.k*x.a)*sense;
        o[2]=o[2]+(x.k*y.b+y.k*x.b)*sense;
        o[3]=o[3]+(x.a*y.b+x.b*y.a)*sense;
        o[4]=o[4]+x.a*y.a*sense;
        o[5]=o[5]+x.b*y.b*sense;
    };
    product(p.y,q.z,1); product(q.y,p.z,-1);
}

void cylinders(const Base& f,const Q& x,std::vector<Piece>& out,Swaps* w,int rank) {
    auto A=f.A(x),B=f.B(x);
    auto row=lines(f);
    auto flank=[&](const L& l) {
        // Sign of k+a sqrt(A)+b sqrt(B), with one checked square.
        int u=sign({l.k,l.a},A),v=l.b.sign();
        if (!v || u==v) return u;
        if (!u) return v;
        return u*sign({kw(l.k)+kw(l.a)*A-kw(l.b)*B,2*l.k*l.a},A);
    };
    for (int j=0;j<8;++j) {
        int part=j/4;
        if ((part ? B:A).sign()<=0) continue;
        auto& l=row[j];
        int i0=4*part+((j%4)^2),i1=i0^1;
        if ((w?w->direction[j][i0]:det(l,row[i0]).sign())>0) std::swap(i0,i1);
        auto point=[&](int i) {return w?w->intersection_point(j,i,rank):cut(l,row[i]);};
        auto p=point(i0),q=point(i1);
        auto append=[&](T a,T b,bool inner) {
            int k=f.choose(part,inner);
            if (k<0) std::swap(a,b);
            if (k) out.push_back({a,b,l.surface,k});
        };
        if ((part ? A:B).sign()<=0) { append(p,q,false); continue; }
        auto a=p,b=q;
        bool empty=false;
        for (int k=4-4*part;k<8-4*part;++k) {
            auto& m=row[k];
            auto side=[&](const T& t) { return w?w->test[t.pairing][k].sign(rank):flank(distance(t,m)); };
            int u=side(a),v=side(b);
            if (u>=0 && v>=0) { empty=true; break; }
            if (u>0) a=point(k);
            if (v>0) b=point(k);
        }
        if (empty) { append(p,q,false); continue; }
        auto otherwise=[&](const T& t,const T& other) {
            return t.mask ? t.mask!=other.mask : flank(t.y-other.y) || flank(t.z-other.z);
        };
        if (otherwise(p,a)) append(p,a,false);
        append(a,b,true);
        if (otherwise(b,q)) append(b,q,false);
    }
}


void sphere_strips(const Base& f,const Q& x,std::vector<Piece>& out) {
    auto A=f.A(x),B=f.B(x);
    bool section=B.sign()>0 && compare(A,B)>0;
    auto append=[&](T p,T q,int sense,Id surface,bool inner) {
        auto k=f.choose(surface!=0,inner);
        if (k*sense<0) std::swap(p,q);
        if (k) out.push_back({p,q,surface,k,surface==0});
    };
    for (int u:{-1,1}) {
        L y{0,0,u};
        if (B.sign()>0) {
            T l{y,{f.L}},h{y,{f.H}};
            if (section) {
                T a{y,{0,0,0,-1}},b{y,{0,0,0,1}};
                append(l,a,u,3,false); append(a,b,u,3,true); append(b,h,u,3,false);
            } else append(l,h,u,3,false);
            if (u>0) {
                append({{0,0,-1},l.z},{{0,0,1},l.z},1,4,false);
                append({{0,0,-1},h.z},{{0,0,1},h.z},-1,5,false);
            }
        }
        if (A.sign()>0) for (int v:{-1,1}) {
            T z{{},{0,v}},e{{0,u},{}};
            if (section) {
                T m{y,{0,0,0,v}};
                append(z,m,-u*v,0,true); append(m,e,-u*v,0,false);
            } else append(z,e,-u*v,0,B.sign()>0);
        }
    }
}

struct Cell {
    Piece edge;
    Id strip;
    std::array<Id,4> end;
    std::array<std::vector<Id>,2> transverse;
    std::array<Id,2> along{};
};
struct Partition {
    Base f;
    std::vector<Slice> z;
    std::vector<Cell> cells;
};

W mul(W a,W b,const Q& w) { return {a.k*b.k+a.m*b.m*w,a.m*b.k+a.k*b.m}; }
// When another strip appears or disappears on the whole ruling, also insert its intermediate nodes. At the
// sphere the quadrants are already shared at both extremes and in the middle.
std::vector<Id> transverse(const Slice& s,Id p,Id q,bool arc) {
    if (p==q) return {p};
    if (arc) return {p,q};
    auto find=[&](Id i)->const Slice::Node& {
        for (auto& k:s.knots) if (k.index==i) return k;
        throw std::logic_error("unknown cross node");
    };
    auto& a=find(p);
    auto& b=find(q);
    if (a.mask && b.mask) {
        // A point lies on [p,q] exactly when no line separates it from both end points. The support line and
        // the two end limiters are in the masks too.
        std::vector<Id> row{p,q};
        for (auto& k:s.knots) {
            if (k.index==p || k.index==q || (k.mask&~(a.mask|b.mask))) continue;
            auto it=row.begin()+1;
            while (!(find(*it).mask&~(a.mask|k.mask))) ++it;
            row.insert(it,k.index);
        }
        return row;
    }
    auto y=b.y-a.y,z=b.z-a.z;
    auto projection=[&](const Slice::Node& k) { return mul(y,k.y-a.y,s.w)+mul(z,k.z-a.z,s.w); };
    auto length=projection(b);
    std::vector<Id> row{p,q};
    for (auto& k:s.knots) {
        if (k.index==p || k.index==q) continue;
        if (sign(mul(y,k.z-a.z,s.w)-mul(z,k.y-a.y,s.w),s.w)) continue;
        auto t=projection(k);
        if (sign(t,s.w)<=0 || sign(t-length,s.w)>=0) continue;
        auto it=row.begin()+1;
        while (sign(t-projection(find(*it)),s.w)>0) ++it;
        row.insert(it,k.index);
    }
    return row;
}

bool same(const T& a,const T& b,bool equal) {
    if (a.mask) return a.mask==b.mask;
    auto zero=[&](L x) {
        return !x.k.sign() && !x.h.sign() && (equal ? !(x.a+x.b).sign() : !x.a.sign() && !x.b.sign());
    };
    return zero(a.y-b.y) && zero(a.z-b.z);
}
void connect(BRep& b,Partition& o) {
    auto& g=*b.freeform;
    std::map<std::pair<Id,Id>,Id> def,count;
    std::map<std::tuple<Id,Id,Id>,Id> cross_edge;
    for (auto& v:o.cells) for (Id j=0;j<2;++j) {
        auto& row=v.transverse[j];
        row=transverse(o.z[v.strip+j],v.end[2*j],v.end[2*j+1],v.edge.arc);
        if (o.f.orthogonal) for (Id k=1;k<row.size();++k) ++count[std::minmax(row[k-1],row[k])];
    }
    std::vector<std::pair<T,Id>> branch;
    Id strip=none;
    auto& h=b.half_edges;
    for (auto& v:o.cells) {
        if (v.strip!=strip) { branch.clear(); strip=v.strip; }
        auto f=Id(b.faces.size()),l=Id(b.loops.size()),start=Id(h.size());
        Surface d{-1,0}; d.definition=v.edge.surface;
        // Both cap surfaces point along the positive axis. At the start of the cylinder the outside points
        // against that axis.
        const bool lower=d.definition==1 || d.definition==4;
        b.faces.push_back({d,lower?-v.edge.sense:v.edge.sense,none,{l}});
        b.loops.push_back({start,f});
        auto step=[&](Id p,Id q,const T* t=nullptr) {
            Id j=Id(h.size()),r=none;
            auto cell_key=std::make_tuple(std::min(p,q),std::max(p,q),Id(0));
            if (t) {
                for (auto& k:branch) if (same(*t,k.first,o.f.equal)) { r=k.second; break; }
            } else {
                // Line contact of a plane with a lateral. The union keeps the two original shells. When a hole
                // touches from inside, a material sector lies on each side of the cut.
                if (o.f.orthogonal && count.at(std::minmax(p,q))==4)
                    std::get<2>(cell_key)=o.f.op==OpKind::plus ? v.edge.surface/3:v.strip;
                auto i=cross_edge.find(cell_key);
                if (i!=cross_edge.end()) r=i->second;
            }
            if (r==none) {
                r=Id(b.edges.size());
                b.edges.push_back({p,q,j,none,Curve{-1}});
                if (t) branch.emplace_back(*t,r);
                else cross_edge[cell_key]=r;
            } else {
                auto& e=b.edges[r];
                if (e.back!=none || e.a!=q || e.b!=p) throw std::logic_error("orientation of cross strip");
                e.back=j;
                h[e.forward].opposite=j;
                auto a=b.faces[b.loops[h[e.forward].loop].face].surface.definition;
                auto c=d.definition;
                if (a!=c) {
                    auto key=std::minmax(a,c);
                    if (!def.count(key)) {
                        def[key]=Id(g.curves.size());
                        g.curves.emplace_back(g.surfaces[a],g.surfaces[c]);
                    }
                    e.curve.definition=def.at(key);
                }
            }
            h.push_back({p,j+1,b.edges[r].forward==j ? none:b.edges[r].forward,l,r});
            return r;
        };
        auto& p=v.end;
        for (Id j=0;j<2;++j) {
            auto& row=v.transverse[j];
            if (j==0) for (Id k=1;k<row.size();++k) step(row[k-1],row[k]);
            else for (Id k=Id(row.size()-1);k>0;--k) step(row[k],row[k-1]);
            if (j==0) v.along[1]=step(p[1],p[3],&v.edge.q);
            else v.along[0]=step(p[2],p[0],&v.edge.p);
        }
        h.back().next=start;
    }
    for (auto& e:b.edges) if (e.back==none) throw Unsupported("unconnected cross strip");
    for (Id j=0;j<b.faces.size();++j) {
        if (b.faces[j].shell!=none) continue;
        auto id=Id(b.shells.size());
        auto& s=b.shells.emplace_back();
        std::vector<Id> row{j};
        while (!row.empty()) {
            auto k=row.back(); row.pop_back();
            auto& v=b.faces[k];
            if (v.shell!=none) continue;
            v.shell=id;
            s.faces.push_back(k);
            Id a=b.loops[v.loops.front()].begin,t=a;
            do {
                row.push_back(b.loops[h[h[t].opposite].loop].face);
                t=h[t].next;
            } while (t!=a);
        }
    }
}

// Keep the exact node in the B-rep. At a point contact the separate closed fans each get an index in the
// display mesh.
std::vector<Id> fans(const BRep& b,Mesh& n) {
    auto& h=b.half_edges;
    std::vector<Id> id(h.size(),none);
    for (Id j=0;j<h.size();++j) if (id[j]==none) {
        auto& k=b.freeform->knots[h[j].begin];
        M p;
        for (int i=0;i<3;++i) {
            auto w=k.bounds(i);
            p[i]=(w[0]+w[1])/2;
        }
        Id a=Id(n.samples.size()),t=j;
        n.samples.push_back(p);
        do { id[t]=a; t=h[h[t].opposite].next; } while (t!=j);
    }
    return id;
}

struct Numbers {
    M o,ex,ey,ez;
    double R,r,d;
    M point(double x,double y,double z) const {
        M p;
        for (int j=0;j<3;++j) p[j]=o[j]+ex[j]*x+ey[j]*y+ez[j]*z;
        return p;
    }
};
Mesh mesh(const BRep& b,const Partition& o) {
    Mesh n;
    std::array<M,4> normal{};
    double distance=0;
    auto aside=[&](M p,unsigned mask) {
        for (int j=0;j<8;++j) {
            int sign=int((mask>>j)&1)-int((mask>>(j+8))&1);
            double d=sign*(j%2?1:-1)*distance*(j<4?1:3);
            for (int h=0;h<3;++h) p[h]+=d*normal[j/2][h];
        }
        return p;
    };
    auto knots=fans(b,n);
    auto& f=o.f;
    auto approximate=[](const V& v)->M { return {v[0].value(),v[1].value(),v[2].value()}; };
    Numbers g{approximate(f.o),approximate(f.ex),approximate(f.ey),approximate(f.ez),f.R.value(),f.r.value(),f.d.value()};
    auto append=[&](M p) { n.samples.push_back(p); return Id(n.samples.size()-1); };
    auto three=[&](Id i,Id j,Id k) { n.triangles.push_back({i,j,k}); };
    auto connect_row=[&](const std::vector<Id>& l,const std::vector<Id>& r) {
        std::size_t i=0,j=0;
        while (i+1<l.size() || j+1<r.size()) {
            if (j+1==r.size() || (i+1<l.size() && (i+1)*(r.size()-1)<=(j+1)*(l.size()-1))) {
                three(l[i],l[i+1],r[j]); ++i;
            } else {
                three(l[i],r[j+1],r[j]); ++j;
            }
        }
    };
    const double pi=pi_d;
    const Id m=Id(std::clamp(std::ceil(pi*std::sqrt(std::max(g.R,g.r)/(6400*b.freeform->unit))),detail::mesh_minimum(12.,32.),100.));
    const Id k=m/2;
    // Round the samples of the already ordered sections monotonically for the mesh. At a very small angle
    // several x values can fall in the same double. The strips, edges and integrals are already fixed then and
    // use only algebraic numbers.
    std::vector<double> display,widths;
    if (f.trim) {
        std::vector<double> bounds;
        for (auto& s:o.z) {
            bounds.push_back(is_double(s.x));
            widths.push_back(is_double(s.a.k.real()));
        }
        double scale=double(b.freeform->unit);
        for (std::size_t j=1;j<bounds.size();++j) {
            for (Id t=0;t<m;++t) {
                double frac=(1-dmath::cos(pi*t/m))/2;
                display.push_back((bounds[j-1]+(bounds[j]-bounds[j-1])*frac)/scale);
            }
        }
        display.push_back(bounds.back()/scale);
        // A thin strip must still be visible after the projection along ex, the addition to the origin and the
        // conversion to µm.
        double range=std::max({std::abs(g.o[0]),std::abs(g.o[1]),std::abs(g.o[2])})
            +std::max(g.R,g.r)+std::max({std::abs(f.l.value()),std::abs(f.h.value()),
                                          std::abs(f.L.value()),std::abs(f.H.value())})/f.s.value();
        const double step=0x1p-47*range/scale;
        for (std::size_t j=1;j<display.size();++j)
            display[j]=std::max(display[j],display[j-1]+step);
        for (auto& x:display) x*=scale;
        // A second narrow direction can lie in the section itself. Shift along the outward normals according to
        // the signs of the eight half-planes. The map is monotone because a sign change increases the
        // projection distance on that normal.
        auto u=cross_face::operator*(f.ey,f.s),v=cross_face::operator*(f.ez,f.s);
        normal={approximate(out(f.ex,u)),approximate(u),approximate(out(v,f.ex)),approximate(v)};
        distance=step*scale;
        std::vector<M> end_points(b.freeform->knots.size());
        for (std::size_t j=0;j<o.z.size();++j) for (auto& point:o.z[j].knots) {
            // In this chart only the x parameter is a nested root.
            if (point.y.m.sign() || point.z.m.sign()) throw std::logic_error("unknown boundary root");
            for (int i=0;i<3;++i) {
                auto p=f.o[i]+f.ey[i]*point.y.k+f.ez[i]*point.z.k;
                end_points[point.index][i]=is_double(p.real())+display[j*m]*g.ex[i];
            }
            end_points[point.index]=aside(end_points[point.index],point.mask);
        }
        for (Id j=0;j<knots.size();++j)
            n.samples[knots[j]]=end_points[b.half_edges[j].begin];
    }
    std::vector<std::vector<Id>> along(b.edges.size()),arcs(b.edges.size());
    // Two different edges along a tangent can have the same end nodes. Give each edge its own intermediate
    // sample, so the two material fans are also distinct in a triangle mesh.
    std::map<std::pair<Id,Id>,int> multiplicity;
    if (f.orthogonal) for (auto& e:b.edges) ++multiplicity[std::minmax(e.a,e.b)];
    auto between=[&](std::vector<Id>& row,Id p,Id q,double x) {
        // Spherical interpolation on an arc of at most one quadrant.
        auto a=n.samples[p],e=n.samples[q],c=g.point(x,0,0);
        const double radius=std::sqrt(std::max(0.,(g.R-x)*(g.R+x)));
        for (Id j=1;j<k;++j) {
            M v;
            for (int i=0;i<3;++i) v[i]=(a[i]-c[i])*(k-j)+(e[i]-c[i])*j;
            const auto s=radius/dmath::hypot(v[0],v[1],v[2]);
            for (int i=0;i<3;++i) v[i]=c[i]+s*v[i];
            row.push_back(append(v));
        }
    };
    for (Id j=0;j<o.cells.size();++j) {
        auto& v=o.cells[j];
        const double l=is_double(o.z[v.strip].x),r=is_double(o.z[v.strip+1].x);
        auto h=b.loops[b.faces[j].loops.front()].begin;
        std::array<std::vector<Id>,2> end;
        for (int i=0;i<2;++i) {
            auto& row=end[i];
            row.push_back(knots[h]);
            for (std::size_t t=1;t<v.transverse[i].size();++t) {
                auto& e=b.half_edges[h];
                auto q=knots[e.next];
                if (v.edge.arc) {
                    auto& arc=arcs[e.edge];
                    if (arc.empty()) between(arc,row.back(),q,i ? r:l);
                    if (h==b.edges[e.edge].forward) row.insert(row.end(),arc.begin(),arc.end());
                    else row.insert(row.end(),arc.rbegin(),arc.rend());
                } else if (f.orthogonal) {
                    auto& r0=b.edges[e.edge];
                    if (multiplicity.at(std::minmax(r0.a,r0.b))>1) {
                        auto& edge=arcs[e.edge];
                        if (edge.empty()) {
                            M middle;
                            for (int j0=0;j0<3;++j0)
                                middle[j0]=(n.samples[row.back()][j0]+n.samples[q][j0])/2;
                            edge.push_back(append(middle));
                        }
                        row.push_back(edge.front());
                    }
                }
                row.push_back(q);
                h=e.next;
            }
            h=b.half_edges[h].next;
            if (i) std::reverse(row.begin(),row.end());
        }
        auto previous=end[0];
        auto coef=[](L d) { return std::array<double,4>{d.k.value(),d.a.value(),d.b.value(),d.h.value()}; };
        std::array<std::array<double,4>,4> c{coef(v.edge.p.y),coef(v.edge.p.z),coef(v.edge.q.y),coef(v.edge.q.z)};
        M base_point[2]{},slope[2]{};
        if (f.trim) for (int side:{0,1}) {
            auto& p=side ? v.edge.q : v.edge.p;
            for (int i=0;i<3;++i) {
                auto k0=f.o[i]+f.ey[i]*p.y.k+f.ez[i]*p.z.k;
                auto k1=f.ey[i]*(p.y.a+p.y.b)+f.ez[i]*(p.z.a+p.z.b);
                base_point[side][i]=is_double(k0.real());
                slope[side][i]=is_double(k1.real());
            }
        }
        // A thin strip at near-tangency needs fewer columns in binary32 to keep the end points distinct.
        const Id count=detail::fine_mesh && !f.trim && r-l<1e-4*std::min(g.R,g.r) ? 12 : m;
        for (Id t=1;t<count;++t) {
            auto frac=(1-dmath::cos(pi*t/count))/2;
            auto x=l+(r-l)*frac;
            auto A=(g.R-x)*(g.R+x),B=(g.r-(x-g.d))*(g.r+(x-g.d));
            if (f.trim) {
                // Keep the end widths also when both x ends round to the same double for nearly parallel axes.
                double left=widths[v.strip];
                double right=widths[v.strip+1];
                A=B=(1-frac)*left*left+frac*right*right+
                    frac*(1-frac)*(r-l)*(r-l);
            }
            auto a=std::sqrt(std::max(0.,A)),u=std::sqrt(std::max(0.,B)),w=std::sqrt(std::max(0.,A-B));
            auto number=[&](int i) { return c[i][0]+c[i][1]*a+c[i][2]*u+c[i][3]*w; };
            auto long_edge=[&](int i) {
                auto& row=along[v.along[i]];
                if (row.size()<t) {
                    M p;
                    if (f.trim) {
                        for (int d=0;d<3;++d)
                            p[d]=base_point[i][d]+slope[i][d]*a+g.ex[d]*display[v.strip*m+t];
                        p=aside(p,i?v.edge.q.mask:v.edge.p.mask);
                    } else p=g.point(x,number(2*i),number(2*i+1));
                    row.push_back(append(p));
                }
                return row[t-1];
            };
            std::vector<Id> row{long_edge(0)};
            auto q=long_edge(1);
            if (v.edge.arc) between(row,row.front(),q,x);
            row.push_back(q);
            connect_row(previous,row);
            previous=std::move(row);
        }
        connect_row(previous,end[1]);
    }
    return n;
}

G mul(const Q& t,const G& w,std::size_t bits) {
    if (t.rational()) return w*t.fraction().t/t.fraction().n;
    auto v=i::bounds(t.real(),bits);
    Z l=v.low*w.low,h=l;
    for (auto a1:{v.low,v.high}) for (auto a2:{w.low,w.high}) {
        if (compare(l,a1*a2)>0) l=a1*a2;
        if (compare(h,a1*a2)<0) h=a1*a2;
    }
    return {l,h,v.denominator*w.denominator};
}
G strip_flux(const Partition& o,const algebra::Surface& a,const algebra::Surface& b,std::size_t bits) {
    G sum;
    auto d=o.f.d.real();
    auto zero=[](const Slice& s) {
        auto zero=[](const W& w){return !w.k.sign() && !w.m.sign();};
        return int(zero(s.b))+2*int(zero(s.a));
    };
    std::vector<StepSurface> terms(o.z.size()-1);
    for (auto& v:o.cells) tally(terms[v.strip],v.edge.p,v.edge.q);
    for (Id j=0;j<terms.size();++j) {
        auto& p=terms[j];
        auto& l=o.z[j]; auto& h=o.z[j+1];
        if (o.f.equal) {
            p[1]=p[1]+p[2]; p[4]=p[4]+p[3]+p[5];
            p[2]=p[3]=p[5]=0;
        }
        auto append=[&](const Q& t,const G& g){sum=sum+mul(t/(2*o.f.s),g,bits);};
        if (p[0].sign()) append(p[0],i::bounds(h.x,bits)-i::bounds(l.x,bits));
        if (p[1].sign() || p[4].sign()) {
            auto t=disk_integrals(a.r,l.x,h.x,bits);
            if (p[1].sign()) append(p[1],t[1]);
            if (p[4].sign()) append(p[4],t[2]);
        }
        if (p[2].sign() || p[5].sign()) {
            auto t=disk_integrals(b.r,l.x-d,h.x-d,bits);
            if (p[2].sign()) append(p[2],t[1]);
            if (p[5].sign()) append(p[5],t[2]);
        }
        if (p[3].sign()) append(p[3],product_integral(a,b,l.x,h.x,zero(l),zero(h),bits));
    }
    return sum;
}
}

namespace {
struct CrossMesh {
    std::shared_ptr<const Partition> o;
    Mesh operator()(const BRep& b) const { return mesh(b,*o); }
};
}

std::optional<IntersectArc> intersect_arc(const BRep& b,Id edge) {
    auto k=b.freeform ? b.freeform->mesh.target<CrossMesh>() : nullptr;
    if (!k) return {};
    const auto& o=*k->o;
    const auto& f=o.f;
    for (auto& v:o.cells) for (int j=0;j<2;++j) if (edge==v.along[j]) {
        auto& t=j ? v.edge.q:v.edge.p;
        auto from=b.edges[edge].a==v.end[j] ? 0:1;
        IntersectArc e{o.z[v.strip+from].x,o.z[v.strip+1-from].x,f.R,f.r,f.d,f.o,f.ex};
        for (int i=0;i<3;++i) {
            e.p[i]=e.p[i]+f.ey[i]*t.y.k+f.ez[i]*t.z.k;
            e.a[i]=f.ey[i]*t.y.a+f.ez[i]*t.z.a;
            e.b[i]=f.ey[i]*t.y.b+f.ez[i]*t.z.b;
            e.h[i]=f.ey[i]*t.y.h+f.ez[i]*t.z.h;
        }
        return e;
    }
    return {};
}

std::optional<std::array<double,3>> cross_point(const BRep& b,Id edge,double t) {
    auto k=intersect_arc(b,edge);
    if (!k) return {};
    double x=(1-t)*is_double(k->x0)+t*is_double(k->x1),y=x-k->d.value();
    double R=k->R.value(),r=k->r.value(),A=(R-x)*(R+x),B=(r-y)*(r+y);
    double a=std::sqrt(std::max(0.,A)),v=std::sqrt(std::max(0.,B)),h=std::sqrt(std::max(0.,A-B));
    std::array<double,3> p;
    for (int i=0;i<3;++i)
        p[i]=k->p[i].value()+x*k->u[i].value()+a*k->a[i].value()+v*k->b[i].value()+h*k->h[i].value();
    return p;
}

std::optional<BRep> cross(const std::vector<Operation>& ops) {
    if (ops.size()!=2) return {};
    bool swap_ends=ops[1].shape==Shape::sphere;
    auto& a=ops[swap_ends?1:0];
    auto& b=ops[swap_ends?0:1];
    if ((a.shape!=Shape::cyl && a.shape!=Shape::sphere) || b.shape!=Shape::cyl) return {};
    BRep out;
    out.freeform=std::make_shared<Geometry>();
    auto& g=*out.freeform;
    auto o=std::make_shared<Partition>();
    auto& f=o->f;
    f=base(a,b);
    f.op=ops[1].kind; f.reversed=swap_ends;
    for (auto v:{&a,&b}) {
        if (v->shape==Shape::sphere) {
            auto d=algebra::sphere(v->corner,v->radius);
            g.surfaces.insert(g.surfaces.end(),3,d);
        } else {
            auto u=vector(v->direction);
            auto d=in(u,vector(v->corner)).fraction().t;
            g.surfaces.push_back(algebra::cylinder(v->corner,v->direction,v->radius));
            auto t=axis_start(*v).fraction();
            if (t.sign()) g.caps.emplace(Id(g.surfaces.size()),EndCap{v->direction,0,{},{},t});
            g.surfaces.push_back(algebra::face(v->direction,d));
            auto length=norm(u);
            if (length.rational() && !t.sign()) d+=length.fraction().t*v->length;
            else g.caps.emplace(Id(g.surfaces.size()),EndCap{v->direction,v->length,{},{},t});
            g.surfaces.push_back(algebra::face(v->direction,d));
        }
    }
    auto& z=o->z;
    for (auto& x:{-f.R,f.R,f.d-f.r,f.d+f.r}) z.push_back(bound(f,x));
    if (f.sphere) {
        auto x=(kw(f.R)-kw(f.r)+kw(f.d))/(2*f.d);
        if (f.A(x).sign()>0) z.push_back(bound(f,x));
    }
    std::optional<Swaps> w;
    if (f.trim) w.emplace(f,z);
    if (f.orthogonal) cap_swaps(f,z);
    std::stable_sort(z.begin(),z.end(),[](auto& p,auto& q){return order(p.x,q.x)<0;});
    z.erase(std::unique(z.begin(),z.end(),[](auto& p,auto& q){return !order(p.x,q.x);}),z.end());
    for (Id j=0;j+1<z.size();++j) {
        auto& l=z[j]; auto& r=z[j+1];
        while (compare(l.x.high(),r.x.low())>=0) { l.x.refine(); r.x.refine(); }
        auto x=(l.x.high()+r.x.low())/2;
        std::vector<Piece> row;
        if (f.sphere) sphere_strips(f,x,row);
        else cylinders(f,x,row,w?&*w:nullptr,std::min(l.rank,r.rank)+1);
        for (auto& v:row) {
            Cell k{v,j,{set(out,f,l,v.p),set(out,f,l,v.q),set(out,f,r,v.p),set(out,f,r,v.q)}};
            o->cells.push_back(std::move(k));
        }
    }
    connect(out,*o);
    for (auto& [surface,cap]:g.caps) {
        auto local=f;
        auto u=vector(cap.axis);
        local.o=f.o-u*(Q(cap.height)/norm(u)+Q(cap.axis_parameter));
        for (auto& v:o->cells) if (v.edge.surface==surface) {
            for (int j=0;j<2;++j) {
                auto& s=z[v.strip+j];
                for (auto p:v.transverse[j]) if (!cap.local.count(p))
                    for (auto& k:s.knots) if (k.index==p)
                        cap.local.emplace(p,node(local,s,k.y,k.z));
            }
        }
    }
    g.compute=[o,a0=g.surfaces[0],b0=g.surfaces[3],a,b](std::size_t bits) {
        if (o->cells.empty()) return G{};
        if (!o->f.sphere) return strip_flux(*o,a0,b0,bits);
        auto& f=o->f;
        bool cap=false;
        for (auto& v:o->cells) if (v.edge.surface==5) cap=true;
        auto sum=sphere_edge_flux(a.radius,b.radius,f.d.real(),f.choose(0,true),f.choose(0,false),bits);
        // The two directed circles of the closing faces together give π r² (z_high-z_low) as long as the caps
        // are untrimmed.
        return cap ? sum+i::cylinder(b.radius,b.length,bits):sum;
    };
    g.mesh=CrossMesh{o};
    return out;
}
} // namespace wkern::freeform
