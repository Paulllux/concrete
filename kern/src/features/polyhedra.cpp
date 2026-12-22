// Convex polyhedra from half-spaces with chamfered or filleted edges and corners.
#include "features/feature_model.h"
#include "solids/radical.h"
#include <cstdio>
#include <map>
#include <numeric>
#include <set>

namespace wkern::feat {
namespace {

// Topology with linear combinations of roots, also after an offset. Only the output and the integrals need an
// interval.
using D=freeform::Radical;
using X=std::array<D,3>;
using Row=std::vector<X>;
using Indices=std::vector<Id>;
using Pair=std::pair<Id,Id>;
D exact(const R& r) {
    require(r.q.has_value(),"non-rational input for polyhedron");
    return *r.q;
}
X exact(const P& p) { return {exact(p[0]),exact(p[1]),exact(p[2])}; }
R measure_value(const D& d) {
    if (d.rational()) return R(d.fraction());
    return R(d.enclose_sum(R(0).i));
}
P measure_point(const X& x) { return {measure_value(x[0]),measure_value(x[1]),measure_value(x[2])}; }
X direction(int k) { X n{}; n[k]=1; return n; }
X operator+(const X& a,const X& b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
X operator-(const X& a,const X& b) { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
X operator*(const X& a,const D& d) { return {a[0]*d,a[1]*d,a[2]*d}; }
X operator/(const X& a,const D& d) { return {a[0]/d,a[1]/d,a[2]/d}; }
D in(const X& a,const X& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
X out(const X& a,const X& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
bool zero(const X& a) { return !a[0].sign() && !a[1].sign() && !a[2].sign(); }
D length(const X& a) { return D::root(in(a,a).fraction()); }
D absd(const D& d) { return d.sign()<0 ? -d:d; }
bool near(const D& a,const D& b,const D& margin) { return compare(absd(a-b),margin)<=0; }
D small(const D& a,const D& b) { return compare(a,b)<0?a:b; }
D large(const D& a,const D& b) { return compare(a,b)>0?a:b; }

struct Half {
    X n; D h; // n.X <= h
    D rest(const X& x) const { return in(n,x)-h; }
    Half times() const { return {n*(-1),-h}; }
    Half shift(D t) const { return {n,h+t*length(n)}; }
    Half simplify() const {
        // The root factor of a common normal vanishes.
        for (auto& a:n) if (a.sign()) {
            auto d=absd(a);
            return {n/d,h/d};
        }
        throw Unsupported("polyhedron without normal");
    }
};

X slice(const Half& a,const Half& b,const Half& c) {
    auto u=out(b.n,c.n);
    auto det=in(a.n,u);
    require(det.sign()!=0,"no unique intersection point between three planes");
    return (u*a.h+out(c.n,a.n)*b.h+out(a.n,b.n)*c.h)/det;
}

struct Side {
    Half f;
    Indices loop;
};
struct Flank {
    Id a,b,i,j; // a -> b on i, b -> a on j
};
struct Solid {
    Row p;
    std::vector<Side> z;
    std::vector<Flank> r;
    void close() {
        r.clear();
        std::map<Pair,Id> table;
        for (Id i=0;i<z.size();++i) {
            auto& v=z[i].loop;
            Id a=v.back();
            for (Id b:v) {
                auto k=table.emplace(std::minmax(a,b),Id(r.size()));
                if (k.second) r.push_back({a,b,i,none});
                else {
                    auto& e=r[k.first->second];
                    require(e.a==b && e.b==a && e.j==none,"invalid side order of polyhedron");
                    e.j=i;
                }
                a=b;
            }
        }
        for (auto& e:r) require(e.j!=none,"open polyhedron");
        require(!r.empty() && p.size()+z.size()==r.size()+2,"degenerate convex polyhedron");
    }

    // Convex hull in the cyclic projection perpendicular to axis k. Nodes from different three-plane sections
    // may coincide exactly.
    void append(const Half& f,Indices v) {
        if (v.size()<3) return;
        int k=0;
        while (!f.n[k].sign()) ++k;
        int a=(k+1)%3,b=(k+2)%3;
        std::stable_sort(v.begin(),v.end(),[&](Id i,Id j) {
            if (int s=compare(p[i][a],p[j][a])) return s<0;
            return compare(p[i][b],p[j][b])<0;
        });
        Indices loop;
        auto part=[&](std::size_t start,Id j) {
            while (loop.size()>=start+2) {
                auto& q=p[loop[loop.size()-2]];
                auto& u=p[loop.back()];
                auto& w=p[j];
                if (((u[a]-q[a])*(w[b]-q[b])-(u[b]-q[b])*(w[a]-q[a])).sign()>0) break;
                loop.pop_back();
            }
            loop.push_back(j);
        };
        for (Id j:v) part(0,j);
        auto n=loop.size()-1;
        for (auto j=v.size()-1;j>0;--j) part(n,v[j-1]);
        loop.pop_back();
        if (loop.size()<3) return;
        if (f.n[k].sign()<0) std::reverse(loop.begin(),loop.end());
        z.push_back({f,std::move(loop)});
    }

    // Intersect only the edges with proven opposite signs. Use their two surfaces, so that the divisor contains
    // no sum of roots, also with four or more planes through the same point.
    void cut(const Half& f) {
        std::vector<int> s;
        bool inner=false,outer=false;
        for (auto& x:p) {
            int t=f.rest(x).sign();
            inner|=t<0; outer|=t>0;
            s.push_back(t);
        }
        if (!outer) return;
        require(inner,"nothing left or lower dimension after face offset");
        Solid q;
        Indices ordinal(p.size(),none);
        std::vector<Indices> created(z.size()+1);
        for (Id i=0;i<p.size();++i) if (s[i]<=0) {
            ordinal[i]=Id(q.p.size());
            if (!s[i]) created.back().push_back(ordinal[i]);
            q.p.push_back(p[i]);
        }
        for (Id i=0;i<z.size();++i)
            for (auto j:z[i].loop) if (s[j]<=0) created[i].push_back(ordinal[j]);
        for (auto& e:r) if (s[e.a]*s[e.b]<0) {
            Id j=Id(q.p.size());
            q.p.push_back(slice(f,z[e.i].f,z[e.j].f));
            created[e.i].push_back(j); created[e.j].push_back(j); created.back().push_back(j);
        }
        for (Id i=0;i<z.size();++i) q.append(z[i].f,std::move(created[i]));
        q.append(f,std::move(created.back()));
        q.close();
        *this=std::move(q);
    }

    D size() const {
        D d;
        for (int k=0;k<3;++k) {
            auto a=p.front()[k],b=a;
            for (auto& x:p) { a=small(a,x[k]); b=large(b,x[k]); }
            d=large(d,b-a);
        }
        return d;
    }
    Id choose(const X& x) const {
        Id found=none;
        for (Id i=0;i<z.size();++i) {
            auto s=z[i].f.rest(x).sign();
            require(s<=0,"face point outside polyhedron");
            if (s) continue;
            require(found==none,"face point on the edge");
            found=i;
        }
        require(found!=none,"face point not on polyhedron");
        return found;
    }
    Indices choose(const Op& o,const D& margin) const {
        Indices v;
        for (auto& edge:o.edges) {
            auto x=exact(edge[0]),y=exact(edge[1]);
            Id found=none;
            for (Id i=0;i<r.size();++i) {
                auto& e=r[i];
                auto& a=p[e.a]; auto& b=p[e.b];
                int k=0;
                for (;k<3;++k)
                    if (!near(small(a[k],b[k]),small(x[k],y[k]),margin) ||
                        !near(large(a[k],b[k]),large(x[k],y[k]),margin)) break;
                if (k!=3) continue;
                require(found==none,"ambiguous edge of polyhedron");
                found=i;
            }
            require(found!=none,"unknown edge of current polyhedron");
            if (std::find(v.begin(),v.end(),found)==v.end()) v.push_back(found);
        }
        require(!v.empty(),"edge selection without edges");
        return v;
    }
};

// For axes at quarter turns the map is exactly a signed permutation.
bool quarter_turn(const Op& o,int& k,int& count) {
    if (!o.rotate) return true;
    auto a=exact(o.rot_axis);
    auto t=exact(o.degrees).fraction()/Q(90);
    if (t.n.bits()!=1) return false;
    for (k=0;k<3;++k) if (a[k].sign()) {
        if (a[(k+1)%3].sign() || a[(k+2)%3].sign()) return false;
        count=(4+a[k].sign()*std::stoi((t.t%4).text()))%4;
        return true;
    }
    return false;
}

Solid base_shape(const Op& o,int axis_box=2) {
    int k=0,m=0;
    require(quarter_turn(o,k,m),"no axis-aligned rotation of polyhedron");
    bool box=o.shape=="box";
    int w=box ? axis_box:o.axis;
    int a=(w+1)%3,b=(w+2)%3;
    if (a>b) std::swap(a,b);
    auto p=exact(o.angle);
    auto d=exact(o.sizes);
    auto h=box ? d[w]:exact(o.length);
    require(h.sign()>0,"non-positive height of polyhedron");
    Solid l;
    if (box) {
        require(d[a].sign()>0 && d[b].sign()>0,"invalid box");
        auto u=direction(a)*d[a],v=direction(b)*d[b];
        l.p={p,p+u,p+u+v,p+v};
    } else {
        for (auto& uv:o.profile) {
            p[a]=exact(uv[0]); p[b]=exact(uv[1]);
            l.p.push_back(p);
        }
        if (l.p.size()>1 && zero(l.p.back()-l.p.front())) l.p.pop_back();
    }
    Id n=Id(l.p.size());
    require(n>=3,"incomplete polyhedron profile");
    for (Id j=0;j<n;++j) l.p.push_back(l.p[j]+direction(w)*h);
    if (o.rotate) for (auto& x:l.p) {
        x=x-exact(o.center);
        for (int i=0;i<m;++i) x=out(direction(k),x)+direction(k)*x[k];
        x=x+exact(o.center)+exact(o.shift);
    }
    auto append=[&](Indices v) {
        auto& x=l.p[v[0]];
        Half f{out(l.p[v[1]]-x,l.p[v[2]]-x),{}};
        f.h=in(f.n,x);
        f=f.simplify();
        int sense=0;
        for (Id i=0;i<l.p.size();++i) {
            int t=f.rest(l.p[i]).sign();
            if (std::find(v.begin(),v.end(),i)!=v.end()) require(!t,"curved prism face");
            else {
                require(t && (!sense || t==sense),"prism profile not strictly convex");
                sense=t;
            }
        }
        if (sense>0) f=f.times();
        l.append(f,std::move(v));
    };
    Indices v(n);
    std::iota(v.begin(),v.end(),Id(0)); append(v);
    std::iota(v.begin(),v.end(),n); append(v);
    for (Id j=0;j<n;++j) {
        auto t=(j+1)%n;
        append({j,t,t+n,j+n});
    }
    l.close();
    return l;
}

// A large rotated cutting box can represent a half-plane with a rounded body diagonal. Test the true rotation
// of all six planes. Replace only an active plane whose signed distance on the whole current polyhedron stays
// within the model margin.
void cut_box(Solid& l,const Op& o,const D& margin) {
    auto u=one(o.rot_axis);
    auto a=o.degrees*pi()/180;
    auto c=cos(a),s=sin(a);
    auto tol=measure_value(margin);
    for (int k=0;k<3;++k) {
        require(o.sizes[k]>0,"non-positive cutting box");
        auto e=axis(k);
        auto v=e*c+cross(u,e)*s+u*((1-c)*u[k]);
        for (int sense:{-1,1}) {
            auto n=v*sense;
            auto h=dot(n,o.center+o.shift)+sense*(o.angle[k]-o.center[k])+(sense>0?o.sizes[k]:R(0));
            bool active=false;
            for (auto& x:l.p) if (dot(n,measure_point(x))>h) { active=true; break; }
            if (!active) continue;
            X diag{};
            for (int j=0;j<3;++j) {
                int t=sign(n[j]);
                require(t!=0,"unknown direction of rotated cutting box");
                diag[j]=t;
            }
            auto scale=root(3);
            auto b=(h*scale+R(Q(1,2))).i;
            auto integer=b.c[0].l.right_floor(b.bits);
            Half f{diag,integer};
            for (auto& x:l.p) {
                auto error=dot(n,measure_point(x))-h-measure_value(f.rest(x))/scale;
                require(-tol<=error && error<=tol,"rotated cutting box outside model margin");
            }
            l.cut(f);
        }
    }
}

Half chamfer_face(const Half& a,const Half& b,D d1,D d2,const Op& o) {
    // The distance on face a has projection d1*sin(gamma) on the unit normal of b. Gamma is the outer angle.
    D u=length(a.n),v=length(b.n),w=length(out(a.n,b.n));
    if (o.with_angle) {
        D t;
        if (o.angle_degrees==30) t=D::root(Q(1,3));
        else if (o.angle_degrees==45) t=1;
        else if (o.angle_degrees==60) t=D::root(3);
        else throw Unsupported("chamfer angle without quadratic tangent");
        d2=d1*t*u*v/(w-in(a.n,b.n)*t);
    }
    require(d1.sign()>0 && d2.sign()>0,"invalid chamfer distance");
    D p=d1*v,q=d2*u;
    return Half{a.n*p+b.n*q,a.h*p+b.h*q-d1*d2*w}.simplify();
}

void chamfer(Solid& l,const Op& o,const Indices& choice) {
    std::set<Id> ref;
    for (auto& p:o.points) ref.insert(l.choose(exact(p)));
    std::vector<Half> slices;
    // Per vertex the chosen edges grouped by incident side face.
    std::vector<std::map<Id,Indices>> incident(l.p.size());
    std::vector<unsigned> degree(l.p.size());
    for (auto& e:l.r) { ++degree[e.a]; ++degree[e.b]; }
    for (auto j:choice) {
        auto e=l.r[j];
        if (!ref.empty()) {
            require(ref.count(e.i)+ref.count(e.j)==1,"no unique reference face for chamfer");
            if (ref.count(e.j)) std::swap(e.i,e.j);
        } else require(!o.with_angle && o.d==o.d2,"reference face missing");
        auto f=chamfer_face(l.z[e.i].f,l.z[e.j].f,exact(o.d),exact(o.d2),o);
        for (Id i=0;i<l.p.size();++i)
            if (i!=e.a && i!=e.b) require(f.rest(l.p[i]).sign()<=0,"chamfer past another vertex");
        for (auto i:{e.a,e.b})
            for (auto k:{e.i,e.j}) incident[i][k].push_back(Id(slices.size()));
        slices.push_back(std::move(f));
    }
    for (Id i=0;i<l.p.size();++i) {
        if (incident[i].size()!=degree[i]) continue;
        Row ring;
        for (auto& [k,r]:incident[i]) if (r.size()==2)
            ring.push_back(slice(l.z[k].f,slices[r[0]],slices[r[1]]));
        // Only a fan chosen completely in this step gets a cap.
        if (ring.size()!=degree[i]) continue;
        auto n=out(ring[1]-ring[0],ring[2]-ring[0]);
        auto f=Half{n,in(n,ring[0])}.simplify();
        if (f.rest(l.p[i]).sign()<0) f=f.times();
        require(f.rest(l.p[i]).sign()>0,"degenerate chamfer corner face");
        for (auto& p:ring) {
            require(!f.rest(p).sign(),"non-coplanar corner cap");
            for (auto& v:l.z) require(v.f.rest(p).sign()<=0,"chamfer corner past the side face");
        }
        for (Id j=0;j<l.p.size();++j)
            if (i!=j) require(f.rest(l.p[j]).sign()<=0,"corner cap past another vertex");
        slices.push_back(std::move(f));
    }
    // Strict overlap of two simultaneous chamfers can swallow a whole surface. A tangent line or touch point
    // may stay.
    std::vector<Half> surfaces;
    for (auto& z:l.z) surfaces.push_back(z.f);
    for (auto& f:slices) l.cut(f);
    surfaces.insert(surfaces.end(),slices.begin(),slices.end());
    for (auto& f:surfaces)
        require(std::any_of(l.p.begin(),l.p.end(),[&](auto& x){return !f.rest(x).sign();}),
            "overlapping chamfers past a face");
}

struct Sizes { R v,a; };
Sizes sizes(const Solid& l) {
    D v,a;
    for (auto& z:l.z) {
        X sum{};
        auto i=z.loop.back();
        for (auto j:z.loop) { sum=sum+out(l.p[i],l.p[j]); i=j; }
        a=a+in(sum,z.f.n)/length(z.f.n);
        v=v+in(sum,l.p[i]);
    }
    return {measure_value(v/6),measure_value(a/2)};
}
Loop contour(const Solid& l,const Side& z,const P& d={}) {
    Loop loop;
    for (auto i:z.loop) loop.emplace_back(measure_point(l.p[i])+d);
    return loop;
}

R outer_angle(const X& a,const X& b) {
    return atan2(measure_value(length(out(a,b))),measure_value(in(a,b)));
}

void grow(Model& m,const Solid& l,const R& r) {
    auto [v,a]=sizes(l);
    std::vector<P> d;
    for (auto& z:l.z) {
        d.push_back(measure_point(z.f.n/length(z.f.n))*r);
        m.face(contour(l,z,d.back()));
    }
    if (!sign(r)) {
        m.volume=v; m.area=a;
        return;
    }
    // Every edge keeps the rectangular piece of its cylinder. The second, reversed side of every end arc lies
    // on the sphere.
    std::vector<std::map<Id,Id>> fan(l.p.size());
    R curved;
    for (auto& e:l.r) {
        auto x=measure_point(l.p[e.a]),y=measure_point(l.p[e.b]);
        auto u=d[e.i],w=d[e.j];
        m.cylinder({y+u,arc(x+u,x),x+w,arc(y+w,y)},x,one(y-x),r);
        fan[e.a][e.j]=e.i;
        fan[e.b][e.i]=e.j;
        curved=curved+norm(y-x)*outer_angle(l.z[e.i].f.n,l.z[e.j].f.n)/2;
    }
    for (Id i=0;i<l.p.size();++i) {
        auto x=measure_point(l.p[i]);
        auto& small_arcs=fan[i];
        Id j=small_arcs.begin()->first;
        Loop loop;
        do {
            loop.push_back(arc(x+d[j],x));
            j=small_arcs.at(j);
            require(loop.size()<=small_arcs.size(),"invalid sphere fan");
        } while (j!=small_arcs.begin()->first);
        require(loop.size()==small_arcs.size(),"split sphere fan");
        m.sphere(std::move(loop),x,r);
    }
    // Steiner and its derivative. The normal fans together cover the sphere.
    m.volume=v+r*(a+r*(curved+r*4*pi()/3));
    m.area=a+r*(2*curved+r*4*pi());
}

Solid shrink(const Solid& l,const D& d,const std::set<Id>& open={}) {
    auto inner=l;
    for (Id i=0;i<l.z.size();++i)
        if (!open.count(i)) inner.cut(l.z[i].f.shift(-d));
    return inner;
}

void hollow(Model& m,const Solid& l,const Op& o) {
    std::set<Id> open;
    for (auto& x:o.points) open.insert(l.choose(exact(x)));
    require(open.size()<l.z.size(),"shell without surfaces");
    auto inner=shrink(l,exact(o.d),open);
    auto [v,a]=sizes(l);
    auto [w,b]=sizes(inner);
    m.volume=v-w; m.area=a+b;
    std::set<Id> holes;
    for (Id i=0;i<l.z.size();++i) {
        auto& z=l.z[i];
        std::vector<Loop> g;
        if (open.count(i)) for (Id j=0;j<inner.z.size();++j) {
            auto& y=inner.z[j];
            if (!zero(y.f.n-z.f.n) || (y.f.h-z.f.h).sign()) continue;
            // Two adjacent openings would share a part of the outer loop. Handle only free, closed inner loops
            // here.
            for (auto k:y.loop) for (Id h=0;h<l.z.size();++h)
                if (h!=i) require(z.f.rest(inner.p[k]).sign()==0 && l.z[h].f.rest(inner.p[k]).sign()<0,
                              "openings share an edge");
            holes.insert(j);
            g.push_back(times(contour(inner,y)));
            X sum{};
            Id t=y.loop.back();
            for (auto k:y.loop) { sum=sum+out(inner.p[t],inner.p[k]); t=k; }
            m.area=m.area-measure_value(in(sum,z.f.n)/length(z.f.n));
        }
        m.face(contour(l,z),std::move(g));
    }
    if (holes.empty()) m.part=-1;
    for (Id j=0;j<inner.z.size();++j)
        if (!holes.count(j)) m.face(times(contour(inner,inner.z[j])));
    m.part=0;
}

// At a non-simple vertex too the sharp offset can give another combination of edges. Start with a homothety
// that encloses all new half-planes, and intersect it with the true planes.
Solid sharp(const Solid& l,const D& d) {
    X c{};
    for (auto& x:l.p) c=c+x;
    c=c/D(Coord(l.p.size()));
    D t=2;
    for (auto& z:l.z) {
        auto depth=-z.f.rest(c);
        auto extra=d*length(z.f.n);
        require(depth.sign()>0,"no interior point of polyhedron");
        while (compare((t-1)*depth,extra)<0) t=t*2;
    }
    auto q=l;
    for (auto& x:q.p) x=c+(x-c)*t;
    for (auto& z:q.z) z.f.h=z.f.h-(t-1)*z.f.rest(c);
    for (auto& z:l.z) q.cut(z.f.shift(d));
    return q;
}

// A positively oriented section on the top cap, with straight pieces and arcs in between. Green for the area
// per arc.
struct Strip {
    Model& m;
    int k;
    R h;
    Loop cap;
    R is_double,perimeter;
    void line(const X& x,const X& y) {
        if (zero(y-x)) return;
        auto a=measure_point(x),b=measure_point(y),d=h*axis(k);
        cap.emplace_back(a);
        m.face({a-d,b-d,b,a});
        is_double=is_double+measure_value(out(x,y)[k]);
        perimeter=perimeter+norm(b-a);
    }
    void round(const X& x,const X& y,const X& middle,const R& r,const R& angle) {
        auto a=measure_point(x),b=measure_point(y),c=measure_point(middle),d=h*axis(k);
        cap.push_back(arc(a,c));
        m.cylinder({arc(a-d,c-d),b-d,arc(b,c),a},c,axis(k),r);
        is_double=is_double+measure_value(out(middle,y-x)[k])+r*r*angle;
        perimeter=perimeter+r*angle;
    }
    void close() {
        m.face(cap);
        auto d=h*axis(k);
        for (auto& r:cap) {
            r.p=r.p-d;
            if (!r.kind.empty()) r.c=r.c-d;
        }
        m.face(times(std::move(cap)));
        m.volume=is_double*h/2;
        m.area=is_double+perimeter*h;
    }
};

struct Bend {
    Half z;
    D radius;
    X c,a,b;
};
void round_parallel(Model& m,const Solid& l,const Indices& choice,const R& r) {
    auto& e=l.r[choice.front()];
    auto t=l.p[e.b]-l.p[e.a];
    int k=0;
    while (!t[k].sign()) ++k;
    auto w=direction(k);
    std::set<Id> chosen;
    for (auto i:choice) {
        auto& f=l.r[i];
        auto d=l.p[f.b]-l.p[f.a];
        require(zero(out(w,d)) && !compare(absd(d[k]),absd(t[k])),"no parallel profile edges");
        chosen.insert(d[k].sign()>0?f.b:f.a);
    }
    auto top=std::find_if(l.z.begin(),l.z.end(),[&](auto& z){return zero(z.f.n-w);});
    require(top!=l.z.end() && top->loop.size()*2==l.p.size(),"no top cap of prism");
    auto& v=top->loop;
    auto h=absd(t[k]);
    std::vector<Bend> row;
    for (std::size_t i=0;i<v.size();++i) {
        Id j=v[i],b=v[(i+1)%v.size()];
        auto x=l.p[j]-w*h;
        require(std::any_of(l.p.begin(),l.p.end(),[&](auto& y){return zero(y-x);}),"varying prism profile");
        auto n=out(l.p[b]-l.p[j],w);
        row.push_back({{n,in(n,l.p[j])},chosen.count(j)?exact(r):D(0),{},{},{}});
    }
    std::vector<Half> away;
    for (;;) {
        auto n=row.size();
        require(n>=3,"prism profile vanished completely");
        for (std::size_t i=0;i<n;++i) {
            auto& b=row[i];
            auto& f=row[(i+n-1)%n].z;
            if (!out(f.n,b.z.n)[k].sign() && in(f.n,b.z.n).sign()<0 && b.radius.sign()) {
                // The faces between f and b were consumed by roundings of radius r, and f and b are parallel and face
                // away from each other: a rolling ball of radius r touches both only if their distance w is 2r (then the
                // face in between keeps zero width and the roundings meet in a half circle, built above). Here
                // 2r > w exactly (on the decimal input): the ball does not fit.
                const D distance=f.h/length(f.n)+b.z.h/length(b.z.n),over=b.radius-distance/D(2);
                if (over.sign()>0) {
                    char text[300];
                    std::snprintf(text,sizeof text,"rounding radius %.17g exceeds half the distance between two parallel faces by "
                                  "%.3g mm (exact, on the decimal input): the rolling ball does not fit between them",
                                  filleted(measure_value(b.radius)),filleted(measure_value(over)));
                    throw Unsupported(text);
                }
            }
            require(out(f.n,b.z.n)[k].sign()>0,"rounded arc reaches a half circle");
            b.c=slice(f.shift(-b.radius),b.z.shift(-b.radius),top->f);
            b.a=b.c+f.n*(b.radius/length(f.n));
            b.b=b.c+b.z.n*(b.radius/length(b.z.n));
        }
        auto i=std::size_t(0);
        for (;i<n;++i) {
            auto& a=row[i]; auto& b=row[(i+1)%n];
            if (in(b.a-a.b,out(w,a.z.n)).sign()>=0) continue;
            require(a.radius.sign() && b.radius.sign(),"fillet past a corner not chosen");
            // The two adjacent equal fillets use up this face in between. Check the touch circle again against
            // the vanished wall.
            away.push_back(a.z);
            row.erase(row.begin()+i);
            break;
        }
        if (i==n) break;
    }
    Strip s{m,k,measure_value(h),{},{},{}};
    for (std::size_t i=0;i<row.size();++i) {
        auto& b=row[i];
        if (b.radius.sign()) {
            auto& f=row[(i+row.size()-1)%row.size()].z;
            for (auto& z:away) if (out(f.n,z.n)[k].sign()>0 && out(z.n,b.z.n)[k].sign()>0)
                require(z.shift(-b.radius).rest(b.c).sign()<=0,"touch arc outside vanished prism face");
            s.round(b.a,b.b,b.c,r,outer_angle(f.n,b.z.n));
        }
        s.line(b.b,row[(i+1)%row.size()].a);
    }
    s.close();
}

// Two chosen side faces of a prism. The free plate edges run along the normal, only the bend gets a miter.
void pleat(Model& m,const Solid& l,const Op& o,int k,const R& h) {
    std::set<Id> face;
    for (auto& p:o.points) face.insert(l.choose(exact(p)));
    require(face.size()==2,"two side faces expected for the bend");
    auto w=direction(k);
    auto top=std::find_if(l.z.begin(),l.z.end(),[&](auto& z){return zero(z.f.n-w);});
    require(top!=l.z.end(),"no cap for the bend");
    auto f=l.z[*face.begin()].f,g=l.z[*face.rbegin()].f;
    require(!f.n[k].sign() && !g.n[k].sign(),"bend does not lie along the prism axis");
    if (out(f.n,g.n)[k].sign()<0) std::swap(f,g);
    auto x=slice(f,g,top->f);
    auto& v=top->loop;
    auto it=std::find_if(v.begin(),v.end(),[&](Id i){return zero(l.p[i]-x);});
    require(it!=v.end(),"plate faces are not adjacent");
    auto a=l.p[it==v.begin()?v.back():*(it-1)];
    auto b=l.p[it+1==v.end()?v.front():*(it+1)];
    auto shifted=[&](D d) {
        auto p=a+f.n*(d/length(f.n)),q=b+g.n*(d/length(g.n));
        auto y=slice(f.shift(d),g.shift(d),top->f);
        require(in(y-p,x-a).sign()>0 && in(q-y,b-x).sign()>0,"bend past the plate edge");
        return Row{p,y,q};
    };
    auto outer=shifted(o.side=="inside"?D(0):exact(o.d));
    auto inner=shifted(o.side=="outside"?D(0):-exact(o.d));
    outer.insert(outer.end(),inner.rbegin(),inner.rend());
    Strip s{m,k,h,{},{},{}};
    for (std::size_t i=0;i<outer.size();++i) s.line(outer[i],outer[(i+1)%outer.size()]);
    s.close();
}
bool polyhedron(const Op& o) {
    return o.shape=="box" || o.shape=="prism_x" || o.shape=="prism_y" || o.shape=="prism_z";
}
bool hollow_profile(const Op& o) {
    auto& p=o.profile;
    int sense=0;
    for (std::size_t i=0;i<p.size();++i) {
        auto& a=p[i]; auto& b=p[(i+1)%p.size()]; auto& c=p[(i+2)%p.size()];
        int t=sign((b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0]));
        if (t && sense && t!=sense) return true;
        if (t) sense=t;
    }
    return false;
}
}

bool angle9(const Ops& ops,Model& m) {
    if (ops.size()<2 || !polyhedron(ops.front()) || hollow_profile(ops.front())) return false;
    auto& last=ops.back();
    auto& kind=last.kind;
    if (kind!="offset" && kind!="shell" && kind!="fillet" && kind!="chamfer" && kind!="thicken") return false;
    if (kind=="shell" && (last.side!="inside" || (ops.size()==2 && ops[0].shape=="box"))) return false;
    if (kind=="thicken" && (ops.size()!=2 || ops[0].rotate || ops[0].shape=="box" || !last.cut)) return false;
    for (std::size_t j=1;j<ops.size();++j) {
        if (!ops[j].course.empty()) return false;
        if (j+1<ops.size() && ops[j].kind!="chamfer" &&
            (ops[j].kind!="intersect" || !polyhedron(ops[j]))) return false;
    }
    auto l=base_shape(ops.front());
    auto margin=l.size()/1000000000;
    for (std::size_t j=1;j<ops.size();++j) {
        const auto& o=ops[j];
        if (o.kind=="intersect") {
            int k=0,a=0;
            if (o.shape=="box" && !quarter_turn(o,k,a)) cut_box(l,o,margin);
            else for (auto& z:base_shape(o).z) l.cut(z.f);
        } else if (o.kind=="chamfer") {
            chamfer(l,o,l.choose(o,margin));
        } else if (o.kind=="fillet") {
            auto choice=l.choose(o,margin);
            if (choice.size()==l.r.size()) grow(m,shrink(l,exact(o.d)),o.d);
            else if (ops.size()==2) round_parallel(m,l,choice,o.d);
            else return false;
            return true;
        } else if (o.kind=="offset") {
            if (o.d<0) grow(m,shrink(l,-exact(o.d)),0);
            else if (o.cut) grow(m,sharp(l,exact(o.d)),0);
            else grow(m,l,o.d);
            return true;
        } else if (o.kind=="shell") {
            hollow(m,l,o);
            return true;
        } else if (o.kind=="thicken") {
            pleat(m,l,o,ops[0].axis,ops[0].length);
            return true;
        } else return false;
    }
    grow(m,l,0);
    return true;
}
}

