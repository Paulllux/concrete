// Cuts of NURBS patches with planes, floors and plates: isolines, walls and intersection curves.
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs {
namespace {

constexpr double eps=1e-10;
using MeshPoles=std::vector<std::vector<P>>;
using Table=std::vector<Row>;

// Halve a tensor product by de Casteljau. The same scheme bounds the height in a disk and the zero set of a
// cutting plane.
template<class T> auto halve(const T& mesh,bool u) {
    T a=mesh,b=mesh;
    auto grid_cell=[&](T& t,int i,int j)->auto& { return u?t[i][j]:t[j][i]; };
    const int n=int(u?mesh.size():mesh.front().size()),m=int(u?mesh.front().size():mesh.size());
    for (int j=0;j<m;++j) for (int k=n-1;k>0;--k) {
        for (int i=0;i<k;++i) grid_cell(b,i,j)=(grid_cell(b,i,j)+grid_cell(b,i+1,j))*.5;
        grid_cell(a,n-k,j)=grid_cell(b,0,j);
    }
    return std::make_pair(a,b);
}

bool upper_floor(const MeshPoles& p,P c,double r,int depth=0) {
    const P a=p.front().front(),b=p.back().back();
    double dx=std::max({a.x-c.x,c.x-b.x,0.}),dy=std::max({a.y-c.y,c.y-b.y,0.});
    if (r>0 && dx*dx+dy*dy>r*r+eps) return true;
    for (auto& row:p) for (P q:row) if (q.z<=c.z+eps) {
        if (depth==16) return false;
        auto [left,right]=halve(p,depth%2==0);
        return upper_floor(left,c,r,depth+1) && upper_floor(right,c,r,depth+1);
    }
    return true;
}

template<class F> double zero(F f) {
    double a=0,b=1,x=f(a),y=f(b);
    if (std::abs(x)<1e-13) return a;
    if (std::abs(y)<1e-13) return b;
    require(x*y<0,"intersection curve leaves the patch");
    for (int i=0;i<55;++i) {
        double m=(a+b)*.5;
        if (x*f(m)>0) a=m;
        else b=m;
    }
    return (a+b)*.5;
}

// Restriction to a rising chart also makes the vertical projection unique if the same surface folds back
// elsewhere.
struct Graph {
    const Patch& l;
    explicit Graph(const Patch& patch):l(patch) {
        require(l.p.size()==std::size_t(l.gu+1) && l.p.front().size()==std::size_t(l.gv+1),
            "cut needs a Bezier patch without inner knots");
        for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
            P p=l.p[i][j];
            require(l.w[i][j]==1 && std::abs(p.x-l.p[i][0].x)<eps && std::abs(p.y-l.p[0][j].y)<eps &&
                (!i || p.x>l.p[i-1][j].x+eps) && (!j || p.y>l.p[i][j-1].y+eps),
                "no polynomial graph with separated, increasing axes after trim");
        }
    }
    P uv(P p) const {
        return {zero([&](double u){return l(u,0).p.x-p.x;}),
                zero([&](double v){return l(0,v).p.y-p.y;}),0};
    }
    // Exact isoline from a to b. First isolate the variable axis, then clip the two ends with de Casteljau.
    Curve iso(P a,P b) const {
        const bool u=a.y==b.y;
        require(u || a.x==b.x,"trim edge is not an isoline");
        double s=u?a.x:a.y,t=u?b.x:b.y,z=u?a.y:a.x;
        if (s>t) return times(iso(b,a));
        require(t>s,"isoline without length");
        std::vector<P> p;
        for (int i=0;i<=(u?l.gu:l.gv);++i) {
            std::vector<P> row;
            for (int j=0;j<=(u?l.gv:l.gu);++j) row.push_back(u?l.p[i][j]:l.p[j][i]);
            for (int k=int(row.size())-1;k>0;--k) for (int j=0;j<k;++j)
                row[j]=row[j]*(1-z)+row[j+1]*z;
            p.push_back(row.front());
        }
        for (int k=int(p.size())-1;k>0;--k) for (int j=0;j<k;++j)
            p[j]=p[j]*(1-s)+p[j+1]*s;
        double f=(t-s)/(1-s);
        for (int k=1;k<int(p.size());++k) for (int j=int(p.size())-1;j>=k;--j)
            p[j]=p[j]*f+p[j-1]*(1-f);
        return bezier(p);
    }
};

P foot(P p,double z=0) { return {p.x,p.y,z}; }

// An upward directed loop, the floor below it and the common wall. Where a slanted face ends on the floor, an
// upright edge disappears.
void wall(Solid& b,const Loop& top,const Curve& floor,double radius=0,P axis={}) {
    Loop loop{floor};
    auto connect=[&](P a,P q) { if (norm(q-a)>eps) loop.push_back(line(a,q)); };
    connect(floor.p.back(),top.back().p.back());
    for (auto i=top.rbegin();i!=top.rend();++i) loop.push_back(times(*i));
    connect(top.front().p.front(),floor.p.front());
    if (radius>0) b.cylinder(axis,{0,0,1},radius,loop);
    else if (loop.size()>2) b.face(loop);
}

struct Bounding {
    Loop upper,lower;
    std::vector<Loop> holes,feet;
    void append(const Loop& roof,const Loop& floor_slab,bool hole) {
        if (hole) {
            holes.push_back(roof);
            feet.push_back(times(floor_slab));
        } else {
            require(upper.empty(),"difference yields separate solids");
            upper=roof;
            lower=times(floor_slab);
        }
    }
    void close(Solid& b,const Patch& l) const {
        require(!upper.empty(),"no material left after cut");
        b.trim(l,upper,holes);
        b.face(lower,feet);
    }
};

// Difference with a rectangle. Collect only the open sides of the remaining parameter cells. Inner edges
// cancel.
template<class F> void rectangle_difference(const Patch& l,P a,P c,F perimeter) {
    Row u{0,1},v{0,1};
    for (P p:{a,c}) {
        if (p.x>l(0,0).p.x && p.x<l(1,1).p.x) u.push_back(zero([&](double t){return l(t,0).p.x-p.x;}));
        if (p.y>l(0,0).p.y && p.y<l(1,1).p.y) v.push_back(zero([&](double t){return l(0,t).p.y-p.y;}));
    }
    std::stable_sort(u.begin(),u.end());
    std::stable_sort(v.begin(),v.end());
    using Node=std::pair<int,int>;
    auto kept=[&](int i,int j) {
        if (i<0 || j<0 || i+1>=int(u.size()) || j+1>=int(v.size())) return false;
        P p=l((u[i]+u[i+1])*.5,(v[j]+v[j+1])*.5).p;
        return p.x<a.x || p.x>c.x || p.y<a.y || p.y>c.y;
    };
    std::map<Node,Node> edge_line;
    for (int i=0;i+1<int(u.size());++i) for (int j=0;j+1<int(v.size());++j) if (kept(i,j)) {
        if (!kept(i,j-1)) edge_line[{i,j}]={i+1,j};
        if (!kept(i+1,j)) edge_line[{i+1,j}]={i+1,j+1};
        if (!kept(i,j+1)) edge_line[{i+1,j+1}]={i,j+1};
        if (!kept(i-1,j)) edge_line[{i,j+1}]={i,j};
    }
    while (!edge_line.empty()) {
        Node start=edge_line.begin()->first,k=start;
        std::vector<P> q;
        do {
            auto following=edge_line.at(k);
            if (q.size()>=2) {
                P x=q[q.size()-2],y=q.back();
                if ((x.x==y.x && y.x==u[k.first]) || (x.y==y.y && y.y==v[k.second])) q.pop_back();
            }
            q.push_back({u[k.first],v[k.second],0});
            edge_line.erase(k);
            k=following;
        } while (k!=start);
        // The last straight piece may also run through several cells.
        const P x=q[q.size()-2],y=q.back(),z=q.front();
        if ((x.x==y.x && y.x==z.x) || (x.y==y.y && y.y==z.y)) q.pop_back();
        double sense=0;
        for (std::size_t i=0;i<q.size();++i) sense+=cross(q[i],q[(i+1)%q.size()]).z;
        perimeter(q,sense<0);
    }
}

void min_block(Solid& b,const Graph& roof,P a,P c) {
    const auto& l=roof.l;
    require(a.x<c.x && a.y<c.y && a.z<0,"invalid cutting block or blind bore");
    for (auto& row:l.p) for (P p:row) require(p.z<c.z,"cutting block does not certainly pass through the roof");
    Bounding r;
    rectangle_difference(l,a,c,[&](const std::vector<P>& q,bool hole) {
        Loop upper,lower;
        for (std::size_t i=0;i<q.size();++i) {
            auto top=roof.iso(q[i],q[(i+1)%q.size()]),floor=line(foot(top.p.front()),foot(top.p.back()));
            wall(b,{top},floor);
            upper.push_back(top);
            lower.push_back(floor);
        }
        r.append(upper,lower,hole);
    });
    r.close(b,l);
}

// On every surface keep the part outside the contact rectangle, in that surface's own parameters. The cut lines
// are straight in 3D, also if the two parametrizations have different speeds.
void plate(Solid& b,const Graph& g,const Patch& other,double z,bool upper) {
    const auto& l=g.l;
    const P a=other.p.front().front(),c=other.p.back().back();
    for (const auto& row:l.p) for (P p:row)
        require(p.z==a.z,"patches to unite do not lie in a common horizontal plane");
    std::vector<Loop> outer,holes;
    rectangle_difference(l,a,c,[&](const std::vector<P>& q,bool hole) {
        Loop loop;
        for (std::size_t i=0;i<q.size();++i) {
            P p=q[i],e=q[(i+1)%q.size()];
            loop.push_back(line(l(p.x,p.y).p,l(e.x,e.y).p));
        }
        (hole?holes:outer).push_back(upper?times(loop):loop);
    });
    require(holes.empty() || outer.size()==1,"undecided contact edge");
    for (auto& loop:outer) b.trim(l,loop,holes,upper);

    // Clip the edge of every wall where the other plate starts or ends. Within the overlap the two walls share
    // an edge there directly.
    Loop closing_face;
    for (int i=0;i<4;++i) {
        auto k=edge(l,i);
        P p=k.p.front(),q=k.p.back();
        Row t{0,1};
        const bool x=i%2==0;
        if (x?(a.y<=p.y && p.y<=c.y):(a.x<=p.x && p.x<=c.x)) {
            for (P r:{a,c}) {
                double f=x?(r.x-p.x)/(q.x-p.x):(r.y-p.y)/(q.y-p.y);
                if (f>0 && f<1) t.push_back(f);
            }
            std::stable_sort(t.begin(),t.end());
        }
        Loop side_ix;
        for (std::size_t j=1;j<t.size();++j)
            side_ix.push_back(line(p+(q-p)*t[j-1],p+(q-p)*t[j]));
        closing_face.push_back(line(foot(p,z),foot(q,z)));
        side_ix.push_back(line(q,foot(q,z)));
        side_ix.push_back(times(closing_face.back()));
        side_ix.push_back(line(foot(p,z),p));
        b.face(upper?side_ix:times(side_ix));
    }
    b.face(upper?closing_face:times(closing_face));
}

// Product of two polynomials in Bernstein form.
Row binom(int n) {
    Row r(n+1,1);
    for (int i=1;i<=n;++i) r[i]=r[i-1]*(n+1-i)/i;
    return r;
}
template<class T> std::vector<T> product(const std::vector<T>& a,const Row& b) {
    const int m=int(a.size())-1,n=int(b.size())-1;
    auto x=binom(m),y=binom(n),z=binom(m+n);
    std::vector<T> r(m+n+1);
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        r[i+j]=r[i+j]+a[i]*(x[i]*y[j]/z[i+j]*b[j]);
    return r;
}

// B_i^g(t) after substituting a (possibly rational) Bézier parameter. In homogeneous form all results use the
// same denominator w^g.
Table base(int g,const Row& t,const Row& w) {
    Row x=t,y=t;
    for (std::size_t i=0;i<t.size();++i) {
        double h=w.empty()?1:w[i];
        x[i]=t[i]*h;
        y[i]=(1-t[i])*h;
    }
    Table r{{1}};
    for (int h=1;h<=g;++h) {
        r.emplace_back();
        for (int i=h;i>=0;--i) {
            if (i==h) r[i]=product(r[i-1],x);
            else {
                r[i]=product(r[i],y);
                if (i) {
                    Row extra=product(r[i-1],x);
                    for (std::size_t j=0;j<extra.size();++j) r[i][j]+=extra[j];
                }
            }
        }
    }
    return r;
}
std::vector<P> lift(const Patch& l,const Row& u,const Row& v,const Row& w={}) {
    auto a=base(l.gu,u,w),b=base(l.gv,v,w);
    std::vector<P> r(a[0].size()+b[0].size()-1);
    for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
        Row k=product(a[i],b[j]);
        for (std::size_t h=0;h<k.size();++h) r[h]=r[h]+l.p[i][j]*k[h];
    }
    return r;
}

// With a linear parameter direction, quadrature over the whole trimmed patch can underestimate the curvature of
// the edge. Insert knots at the extremes and the axis of the circle. The linear interpolation changes neither
// the surface nor its degree or derivatives.
Patch divide(const Patch& l,P c,double r) {
    auto knots=[&](double x,double a,double e) {
        Row k{0,0};
        for (double d:{-r,0.,r}) {
            double t=(x+d-a)/(e-a);
            if (t-k.back()>=1e-6 && 1-t>=1e-6) k.push_back(t);
        }
        k.insert(k.end(),2,1);
        return k;
    };
    P a=l.p.front().front(),e=l.p.back().back();
    Patch q=l;
    if (l.gu==1) {
        q.ku=knots(c.x,a.x,e.x);
        q.p.assign(q.ku.size()-2,l.p.front());
        q.w.assign(q.p.size(),l.w.front());
        for (std::size_t i=0;i<q.p.size();++i) for (int j=0;j<=l.gv;++j) {
            double t=q.ku[i+1];
            q.p[i][j]=l.p[0][j]*(1-t)+l.p[1][j]*t;
        }
    }
    if (l.gv==1) {
        q.kv=knots(c.y,a.y,e.y);
        for (std::size_t i=0;i<q.p.size();++i) {
            P p=q.p[i][0],z=q.p[i][1];
            q.p[i].resize(q.kv.size()-2);
            q.w[i].resize(q.kv.size()-2,1);
            for (std::size_t j=0;j<q.p[i].size();++j) {
                double t=q.kv[j+1];
                q.p[i][j]=p*(1-t)+z*t;
            }
        }
    }
    return q;
}

// For an affine chart in the ground plane the lift of a circular arc is exactly rational of degree 2(gu+gv).
Curve on_roof(const Patch& l,const Curve& arc) {
    const P a=l.p.front().front(),d=l.p.back().back()-a;
    Row u,v,w{1};
    for (P p:arc.p) {
        u.push_back((p.x-a.x)/d.x);
        v.push_back((p.y-a.y)/d.y);
    }
    auto poles=lift(l,u,v,arc.w);
    for (int j=0;j<l.gu+l.gv;++j) w=product(w,arc.w);
    for (std::size_t j=0;j<w.size();++j) poles[j]=poles[j]/w[j];
    return bezier(poles,w);
}

// The roof stays the original patch, also for a hole with a separate inner loop.
void cut_cylinder(Solid& b,const Patch& l,P c,double outer,double inner) {
    const double r=std::max(outer,inner);
    require((outer>0 && inner>=0 && inner<outer) || (outer==0 && inner>0),
        "invalid radius for cylindrical trim");
    require(2*(l.gu+l.gv)<=15,"circle on patch exceeds the supported degree");
    const P a=l.p.front().front(),e=l.p.back().back(),d=e-a;
    require(c.x-r>a.x && c.x+r<e.x && c.y-r>a.y && c.y+r<e.y,
        "cylinder touches or crosses the outer edge of the patch");
    for (int i=0;i<=l.gu;++i) for (int j=0;j<=l.gv;++j) {
        P p=l.p[i][j];
        require(std::abs(p.x-a.x-d.x*i/l.gu)<eps && std::abs(p.y-a.y-d.y*j/l.gv)<eps,
            "cylindrical trim requires an affine ground plane");
    }
    Bounding bounds;
    if (!outer) {
        Loop upper,lower;
        for (int i=0;i<4;++i) {
            auto k=edge(l,i);
            upper.push_back(k);
            lower.push_back(line(foot(k.p.front(),c.z),foot(k.p.back(),c.z)));
            wall(b,{k},lower.back());
        }
        bounds.append(upper,lower,false);
    }
    for (bool hole:{false,true}) {
        const double radius=hole?inner:outer;
        if (radius==0) continue;
        P x{radius,0,0},y{0,hole?-radius:radius,0};
        const P point[]{x,y,x*(-1),y*(-1),x};
        Loop upper,lower;
        for (int i=0;i<4;++i) {
            auto arc=bezier({c+point[i],c+point[i]+point[i+1],c+point[i+1]},{1,std::sqrt(.5),1});
            auto top=on_roof(l,arc);
            upper.push_back(top);
            if (hole) {
                // The projection has the same rational parameter. This exact ruled surface follows the inner
                // circuit and avoids a reversed periodic cylinder chart along the seam.
                auto floor=top;
                for (auto& p:floor.p) p.z=c.z;
                lower.push_back(floor);
                b.append(ruled(floor,top));
            } else {
                lower.push_back(arc);
                wall(b,{top},arc,radius,c);
            }
        }
        bounds.append(upper,lower,hole);
    }
    bounds.close(b,divide(l,c,r));
}

struct FaceSlice {
    double z0,zx,zy;
    double height(P p) const { return z0+zx*p.x+zy*p.y; }
    double difference(P p) const { return height(p)-p.z; }
    P projection(P p) const { return foot(p,height(p)); }
};

// Prove with the convex hull that wherever F = plane - patch can be zero, dF/dt has the same strict sign. Then
// there is at most one intersection point per s and bisection in t suffices.
bool one_branch(const Table& h,bool u,int sign,int depth=0) {
    bool plus=true,min=true,rises=true;
    for (std::size_t i=0;i<h.size();++i) for (std::size_t j=0;j<h[i].size();++j) {
        plus &= h[i][j]>eps;
        min &= h[i][j]<-eps;
        if (u && j) rises &= sign*(h[i][j]-h[i][j-1])>eps;
        if (!u && i) rises &= sign*(h[i][j]-h[i-1][j])>eps;
    }
    if (plus || min || rises) return true;
    if (depth==16) return false;
    auto [a,b]=halve(h,depth%2==0);
    return one_branch(a,u,sign,depth+1) && one_branch(b,u,sign,depth+1);
}

// Fit a parameter t(s) and a space curve together through the zeros at the Chebyshev-Lobatto points. Check the
// whole interval with Bernstein coefficients of the difference between the curve and the lift of (s,t(s)). All
// poles lie on the plane by construction.
constexpr int degree=10;
struct Trace {
    const Patch& l;
    FaceSlice face;
    bool u;
    double s0,s1;
    Curve k{degree,Row(degree+1,0),{},{}};

    void fit(double a,double b,int depth=0) {
        auto s=[&](double x){return s0+(s1-s0)*x;};
        auto point=[&](double x,double y){return u?l(x,y).p:l(y,x).p;};
        const auto weight=binom(degree);
        std::vector<P> p(degree+1);
        Row t(degree+1);
        Table m(degree+1,Row(degree+1));
        for (int i=0;i<=degree;++i) {
            double q=(1-dmath::cos(pi*i/degree))*.5,x=s(a+(b-a)*q);
            t[i]=zero([&](double y){return face.difference(point(x,y));});
            p[i]=point(x,t[i]);
            for (int j=0;j<=degree;++j) m[i][j]=weight[j]*dmath::pow(q,j)*dmath::pow(1-q,degree-j);
        }
        // The Bernstein collocation matrix is totally positive.
        for (int i=0;i<=degree;++i) {
            double d=m[i][i];
            require(d>1e-9,"unstable interpolation of intersection curve");
            for (int h=i;h<=degree;++h) m[i][h]/=d;
            p[i]=p[i]/d;
            t[i]/=d;
            for (int j=0;j<=degree;++j) if (j!=i) {
                double f=m[j][i];
                for (int h=i;h<=degree;++h) m[j][h]-=f*m[i][h];
                p[j]=p[j]-p[i]*f;
                t[j]-=t[i]*f;
            }
        }
        for (auto& q:p) q=face.projection(q);
        Row along{s(a),s(b)};
        auto on_patch=lift(l,u?along:t,u?t:along);
        auto increased=product(p,Row(on_patch.size()-degree,1));
        bool good=true;
        for (auto y:t) good &= y>=-eps && y<=1+eps;
        for (std::size_t i=0;i<on_patch.size();++i) good &= norm(on_patch[i]-increased[i])<1e-9;
        if (!good) {
            require(depth<18 && k.p.size()<8192,"plane-patch intersection curve not accurate enough");
            fit(a,(a+b)*.5,depth+1);
            fit((a+b)*.5,b,depth+1);
            return;
        }
        k.k.insert(k.k.end(),degree,b);
        k.p.insert(k.p.end(),p.begin()+(a==0?0:1),p.end());
    }
};

Curve cut_trace(const Graph& roof,FaceSlice face,P a,P b) {
    const Patch& l=roof.l;
    Table h;
    for (const auto& row:l.p) {
        h.emplace_back();
        for (P p:row) h.back().push_back(face.difference(p));
    }
    P x=roof.uv(a),y=roof.uv(b);
    bool initially=std::abs(x.x-y.x)>=std::abs(x.y-y.y);
    for (bool u:{initially,!initially}) {
        double s0=u?x.x:x.y,s1=u?y.x:y.y;
        if (std::abs(s1-s0)<eps || (!one_branch(h,u,1) && !one_branch(h,u,-1))) continue;
        Trace trace{l,face,u,s0,s1};
        trace.fit(0,1);
        auto& k=trace.k;
        k.k.push_back(1);
        k.w.resize(k.p.size(),1);
        return k;
    }
    throw Unsupported("cut has no unique branch in u or v");
}

// Fill in exactly the missing edge in a circuit, also if the first point of the circuit is itself an
// intersection point.
template<class F> void close(Loop& loop,F make) {
    require(!loop.empty(),"plane-patch cut without edges");
    std::size_t i=0;
    for (;i<loop.size();++i) {
        P p=loop[i].p.back(),q=loop[(i+1)%loop.size()].p.front();
        if (norm(p-q)>eps) {
            loop.insert(loop.begin()+i+1,make(p,q));
            return;
        }
    }
}

void cut_face(Solid& b,const Graph& roof,FaceSlice face) {
    const auto& l=roof.l;
    Loop upper,face_part,lower;
    P angles[]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,0}};
    for (int i=0;i<4;++i) {
        auto k=edge(l,i);
        int swaps=0,sign=0;
        for (P p:k.p) {
            double h=face.difference(p);
            if (std::abs(h)<eps) continue;
            int created=h>0?1:-1;
            if (sign && sign!=created) ++swaps;
            sign=created;
        }
        // Descartes in Bernstein form: at most one inner zero.
        require(sign && swaps<2,"cutting plane touches a patch edge or possibly crosses it several times");
        Row kink{0,1};
        if (swaps) {
            require(std::abs(face.difference(k.p.front()))>eps && std::abs(face.difference(k.p.back()))>eps,
                "two intersection points along the same patch edge");
            kink.push_back(zero([&](double t){return face.difference(k(t));}));
        }
        if (face.height(k.p.front())*face.height(k.p.back())<0)
            kink.push_back(zero([&](double t){return face.height(k(t));}));
        std::stable_sort(kink.begin(),kink.end());
        auto uv=[&](double t){return angles[i]*(1-t)+angles[i+1]*t;};
        Loop edge_wall;
        for (std::size_t j=1;j<kink.size();++j) {
            double s=kink[j-1],t=kink[j];
            P m=k((s+t)*.5);
            if (face.height(m)<-eps) continue;
            bool clipped=face.difference(m)<0;
            auto top=clipped?line(face.projection(k(s)),face.projection(k(t))):roof.iso(uv(s),uv(t));
            (clipped?face_part:upper).push_back(top);
            edge_wall.push_back(top);
        }
        if (!edge_wall.empty()) {
            lower.push_back(line(foot(edge_wall.front().p.front()),foot(edge_wall.back().p.back())));
            wall(b,edge_wall,lower.back());
        }
    }
    // If the cutting plane crosses the floor there is one more straight side. Add it to the edge of the cut
    // face before the space curve.
    close(lower,[&](P p,P q) {
        auto k=line(p,q);
        auto i=std::find_if(face_part.begin(),face_part.end(),[&](const Curve& r){return norm(r.p.back()-p)<eps;});
        require(i!=face_part.end(),"floor cut detached from cutting plane");
        face_part.insert(i+1,k);
        return k;
    });
    bool crosses=false;
    close(upper,[&](P p,P q) {
        auto k=cut_trace(roof,face,p,q);
        close(face_part,[&](P,P){return times(k);});
        crosses=true;
        return k;
    });
    require(crosses,"cutting plane does not cross the roof from edge to edge");
    b.trim(l,upper);
    b.face(face_part);
    b.face(times(lower));
}

} // namespace

void unite_plates(Solid& b,const Patch& first,const Patch& second,double floor_slab,double top) {
    first.check();
    second.check();
    P a=first.p.front().front(),c=first.p.back().back();
    P p=second.p.front().front(),q=second.p.back().back();
    require(floor_slab<a.z && a.z<top && a.x<q.x && a.y<q.y && p.x<c.x && p.y<c.y,
        "plates do not lie above each other or have no contact face");
    plate(b,Graph(first),second,floor_slab,false);
    plate(b,Graph(second),first,top,true);
}

static Graph projection(const Patch& l,P floor={},double radius=0) {
    l.check();
    Graph roof(l);
    require(upper_floor(l.p,floor,radius),"roof not certainly above the floor");
    return roof;
}
void cut_lower_face(Solid& b,const Patch& l,P h) {
    cut_face(b,projection(l),{h.x,h.y,h.z});
}
void subtract_block(Solid& b,const Patch& l,P low,P high) {
    min_block(b,projection(l),low,high);
}
void subtract_cylinder(Solid& b,const Patch& l,P base,double radius,double top) {
    projection(l);
    require(base.z<0,"cylinder does not pass through the floor");
    for (const auto& row:l.p) for (P p:row) require(p.z<top,"cylinder does not certainly pass through the roof");
    cut_cylinder(b,l,foot(base),0,radius);
}
void limit_radial(Solid& b,const Patch& l,P floor,double radius,double hole) {
    require(radius>0,"outer cylinder without positive radius");
    projection(l,floor,radius);
    cut_cylinder(b,l,floor,radius,hole);
}

void cut_radial_lower(Solid& b,const Patch& l,P c,double r,P h) {
    require(r>0 && l.gu==1 && l.gv==1,"double cut needs a cylinder and a bilinear roof");
    projection(l,c,r);
    const P a=l.p.front().front(),e=l.p.back().back();
    require(c.x-r>a.x && c.x+r<e.x && c.y-r>a.y && c.y+r<e.y,
        "cylinder touches or crosses the outer edge of the patch");
    const FaceSlice face{h.x,h.y,h.z};
    require(face.height(c)-r*norm({h.y,h.z,0})>c.z,"cutting plane touches the floor");

    // F = plane - roof = A + Bu + Cv + Duv. In a double zero F and both derivatives vanish. Then F =
    // D(u-u0)(v-v0) and the two intersection branches are the straight isolines through the point.
    const double A=face.difference(a),B=face.difference(l.p[1][0])-A,
                 C=face.difference(l.p[0][1])-A,D=face.difference(e)-A-B-C;
    require(std::abs(D)>eps,"bilinear roof is planar");
    double u=-C/D,v=-B/D;
    require(u>0 && u<1 && v>0 && v<1,"stationary point lies outside the patch");
    P s=l(u,v).p,d=foot(s,c.z)-c;
    require(std::abs(face.difference(s))<eps && norm(d)<r-eps,
        "plane does not touch the bilinear roof inside the cylinder");
    double x=instr::sqrt(r*r-d.y*d.y),y=instr::sqrt(r*r-d.x*d.x);
    P points[]={{x,d.y,0},{d.x,y,0},{-x,d.y,0},{d.x,-y,0}};
    Loop floor_slab;
    Patch roof=divide(l,c,r);
    for (int i=0;i<4;++i) {
        P p=points[i],q=points[(i+1)%4];
        double t=1+dot(p,q)/(r*r);
        require(t>1e-5,"intersection points on the cylinder nearly antipodal");
        auto arc=bezier({c+p,c+(p+q)/t,c+q},{1,instr::sqrt(t*.5),1});
        auto top=on_roof(l,arc);
        bool clipped=face.difference(top(.5))<0;
        if (clipped) {
            top=arc;
            for (P& w:top.p) w=face.projection(w);
        }
        Loop loop{line(s,top.p.front()),top,line(top.p.back(),s)};
        if (clipped) b.face(loop);
        else b.trim(roof,loop);
        wall(b,{top},arc,r,c);
        floor_slab.push_back(arc);
    }
    b.face(times(floor_slab));
}
} // namespace wkern::nurbs
