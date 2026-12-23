// Basis of the NURBS shell: curves, chains, reversing and comparing parametrizations.
#include "nurbs/nurbs.h"
#include <algorithm>
#include <cstdio>
#include <numeric>
#include <set>
#include "core/libm.h"

namespace wkern::nurbs {
namespace {
constexpr double tol=Solid::resolution;
void validation(const Curve& k) {
    require(k.g>=1 && k.g<=15 && k.p.size()>std::size_t(k.g) &&
        k.p.size()==k.w.size() && k.k.size()==k.p.size()+k.g+1 &&
        k.k.front()==0 && k.k[k.g]==0 && k.k[k.p.size()]==1 &&
        k.k.back()==1 && std::is_sorted(k.k.begin(),k.k.end()),"invalid clamped curve");
    for (std::size_t i=0;i<k.p.size();++i) {
        require(k.w[i]>0 && std::isfinite(k.w[i]) && norm(k.p[i])<=1e5,"invalid pole");
        if (i) require(k.k[i]<k.k[i+k.g],"too many equal knots in curve");
    }
}
bool same(const Curve& a,const Curve& b,bool back) {
    // The same parametrization, possibly reversed. Checked per knot span, also if one edge got a higher degree.
    auto check=[&](const Curve& k,bool mirror) {
        int n=a.g+b.g+1;
        for (std::size_t i=k.g;i<k.p.size();++i) if (k.k[i]<k.k[i+1])
            for (int j=0;j<n;++j) {
                double t=k.k[i]+(k.k[i+1]-k.k[i])*j/n;
                if (mirror) t=1-t;
                if (norm(a(t)-b(back?1-t:t))>tol) return false;
            }
        return true;
    };
    return check(a,false) && check(b,back);
}
}
bool same_shape(const Curve& a,const Curve& b) {
    for (int j=1;j<16;++j) {
        const P q=a(j/16.);
        double t=0,best=1e300;
        for (int i=0;i<=64;++i) {
            const double d=norm(b(i/64.)-q);
            if (d<best) { best=d; t=i/64.; }
        }
        for (int it=0;it<40;++it) {
            auto [p,d]=b.touch(t);
            const double dd=dot(d,d);
            if (!(dd>0)) break;
            const double nt=std::clamp(t-dot(p-q,d)/dd,0.,1.);
            if (std::abs(nt-t)<1e-15) { t=nt; break; }
            t=nt;
        }
        if (norm(b(t)-q)>tol) return false;
    }
    return true;
}

Curve bezier(std::vector<P> p,Row w) {
    require(p.size()>=2 && p.size()<=16,"invalid Bezier degree");
    if (w.empty()) w.resize(p.size(),1);
    Row k(p.size(),0);
    k.resize(2*p.size(),1);
    Curve c{int(p.size())-1,std::move(k),std::move(p),std::move(w)};
    validation(c);
    return c;
}
Curve line(P a,P b) { return bezier({a,b}); }
// Consecutive Bézier pieces with end weight one. Inserting the inner knots g times keeps the whole chain one
// curve.
Curve chain(const Loop& pieces) {
    require(!pieces.empty(),"curve chain without pieces");
    const int g=pieces.front().g;
    validation(pieces.front());
    Curve k{g,Row(g+1,0),{pieces.front().p.front()},{1}};
    for (std::size_t i=0;i<pieces.size();++i) {
        const auto& s=pieces[i];
        validation(s);
        require(s.g==g && s.p.size()==std::size_t(g+1) && s.w.front()==1 && s.w.back()==1 &&
            norm(k.p.back()-s.p.front())<1e-10,"incompatible arcs");
        k.k.insert(k.k.end(),g,double(i+1)/pieces.size());
        k.p.insert(k.p.end(),s.p.begin()+1,s.p.end());
        k.w.insert(k.w.end(),s.w.begin()+1,s.w.end());
    }
    k.k.push_back(1);
    return k;
}
Curve times(Curve k) {
    std::reverse(k.p.begin(),k.p.end());
    std::reverse(k.w.begin(),k.w.end());
    std::reverse(k.k.begin(),k.k.end());
    for (auto& t:k.k) t=1-t;
    std::swap(k.a,k.b);
    k.id=-k.id;
    return k;
}
Loop times(Loop l) {
    std::reverse(l.begin(),l.end());
    for (auto& k:l) k=times(std::move(k));
    return l;
}
Curve edge(const Patch& l,int i) {
    if (i%2) {
        auto j=i==1?l.p.size()-1:0;
        Curve k{l.gv,l.kv,l.p[j],l.w[j]};
        return i==1?k:times(k);
    }
    Curve k{l.gu,l.ku,{},{}};
    auto j=i==0?0:l.p.front().size()-1;
    for (std::size_t h=0;h<l.p.size();++h) {
        k.p.push_back(l.p[h][j]);
        k.w.push_back(l.w[h][j]);
    }
    return i==0?k:times(k);
}
Patch ruled(const Curve& a,const Curve& b) {
    validation(a); validation(b);
    require(a.g==b.g && a.k==b.k,"ruled surface needs compatible knots");
    Patch l{a.g,1,a.k,{0,0,1,1},{},{}};
    for (std::size_t i=0;i<a.p.size();++i) {
        l.p.push_back({a.p[i],b.p[i]});
        l.w.push_back({a.w[i],b.w[i]});
    }
    return l;
}
// Does a piece in Bezier form with these first coordinates (each times its weight) stay on the side x >= 0? If none of them is
// negative, or else by halving (de Casteljau): the hull of the poles closes in on the curve.
static bool beside_axis(std::vector<double> x,int depth) {
    if (std::all_of(x.begin(),x.end(),[](double a) { return a>=0; })) return true;
    if (!(x.front()>=0) || !(x.back()>=0) || !depth) return false;
    std::vector<double> low{x.front()},high{x.back()};
    while (x.size()>1) {
        for (std::size_t i=1;i<x.size();++i) x[i-1]=(x[i-1]+x[i])/2;
        x.pop_back();
        low.push_back(x.front()); high.push_back(x.back());
    }
    std::reverse(high.begin(),high.end());
    return beside_axis(std::move(low),depth-1) && beside_axis(std::move(high),depth-1);
}
// A profile to turn about the z axis lies in the half-plane x >= 0. A pole of it may lie past the axis: that of an arc round the inside
// of a ring with a small hole.
static void require_beside_axis(const Curve& k) {
    bool beside=true;
    for (P p:k.p) { require(p.y==0,"profile not in the positive xz half-plane"); beside=beside && p.x>=0; }
    if (beside) return;
    const std::size_t g=std::size_t(k.g);
    for (std::size_t i=1;i+1<k.k.size();++i) // only a chain of Bezier pieces can be halved
        if (k.k[i]>k.k.front() && k.k[i]<k.k.back())
            require(std::count(k.k.begin(),k.k.end(),k.k[i])==k.g,"profile not in the positive xz half-plane");
    for (std::size_t i=0;i+g<k.p.size();i+=g) {
        std::vector<double> x;
        for (std::size_t j=i;j<=i+g;++j) x.push_back(k.p[j].x*k.w[j]);
        require(beside_axis(std::move(x),50),"profile not in the positive xz half-plane");
    }
}
Patch rotate(const Curve& profile,double a,double b) {
    validation(profile);
    require_beside_axis(profile);
    require(b>a && b-a<=2*pi+1e-12,"invalid rotation angle");
    int n=int(std::ceil((b-a)/(pi/2)-1e-13));
    require(n>0,"rotation angle too small");
    Patch l{2,profile.g,{0,0,0},profile.k,{},{}};
    for (int i=0;i<=2*n;++i) {
        double t=a+(b-a)*i/(2*n),w=i%2?dmath::cos((b-a)/(2*n)):1;
        if (i) l.ku.push_back(double((i+1)/2)/n);
        auto& row=l.p.emplace_back();
        auto& gew=l.w.emplace_back();
        for (std::size_t j=0;j<profile.p.size();++j) {
            auto p=profile.p[j];
            row.push_back({p.x*dmath::cos(t)/w,p.x*dmath::sin(t)/w,p.z});
            gew.push_back(w*profile.w[j]);
        }
    }
    l.ku.push_back(1);
    return l;
}

Patch rotate_quarters(const Curve& profile,int first,int k) {
    validation(profile);
    require_beside_axis(profile);
    require(k>=1 && k<=4 && first>=0,"invalid number of quarters");
    // cos t / cos(pi/4) and sin t / cos(pi/4) for t = j pi/4: on the axes (even j) and on the diagonals (odd
    // j).
    static const int c[8]={1,1,0,-1,-1,-1,0,1},s[8]={0,1,1,1,0,-1,-1,-1};
    const double w=dmath::cos(pi/4);
    Patch l{2,profile.g,{0,0,0},profile.k,{},{}};
    for (int i=0;i<=2*k;++i) {
        if (i) l.ku.push_back(double((i+1)/2)/k);
        auto& row=l.p.emplace_back();
        auto& gew=l.w.emplace_back();
        const double g=i%2?w:1;
        for (std::size_t j=0;j<profile.p.size();++j) {
            const auto p=profile.p[j];
            const int a=(2*first+i)%8;
            row.push_back({p.x*c[a],p.x*s[a],p.z});
            gew.push_back(g*profile.w[j]);
        }
    }
    l.ku.push_back(1);
    return l;
}

// A named point is the point with that name; an unnamed one is the first point within the resolution.
Id Solid::point(P p,int name) {
    if (name) if (auto it=named.find(name); it!=named.end()) return it->second;
    if (!name) for (Id i=0;i<points.size();++i) if (norm(points[i]-p)<=tol) return i;
    points.push_back(p);
    if (name) named[name]=Id(points.size()-1);
    return Id(points.size()-1);
}

int Solid::edge_number(const Curve& k) {
    validation(k);
    Id a=point(k.p.front(),k.a),b=point(k.p.back(),k.b);
    // Named edge and ends: the edge is known, whatever the distances.
    if (k.id && k.a && k.b) {
        const int s=k.id>0?1:-1;
        auto [it,created]=edge_names.try_emplace({k.id*s,s>0?k.a:k.b,s>0?k.b:k.a},s*int(edges.size()+1));
        if (created) edges.push_back({a,b,k.nameless()});
        return s*it->second;
    }
    if (a==b && std::all_of(k.p.begin(),k.p.end(),[&](P p){return norm(p-k.p.front())<=tol;})) return 0;
    for (std::size_t i=0;i<edges.size();++i) {
        const auto& e=edges[i];
        if (e.b==a && e.a==b && same(k,e.curve,true)) return -int(i+1);
        if (e.a==a && e.b==b && same(k,e.curve,false)) return int(i+1);
    }
    // The same edge in another parametrization: the first curve stays.
    for (std::size_t i=0;i<edges.size();++i) {
        const auto& e=edges[i];
        if (a!=b && e.b==a && e.a==b && same_shape(k,e.curve)) return -int(i+1);
        if (a!=b && e.a==a && e.b==b && same_shape(k,e.curve)) return int(i+1);
    }
    edges.push_back({a,b,k.nameless()});
    return int(edges.size());
}

void Solid::limit(Field& v,const Loop& l) {
    auto& r=v.loops.emplace_back();
    for (auto& k:l) if (int id=edge_number(k)) r.push_back(id);
    require(!r.empty(),"boundary loop without edges");
}
void Solid::append(const Patch& l,bool around,Loop names) {
    l.check();
    std::array<Curve,4> side;
    for (int i=0;i<4;++i) side[std::size_t(i)]=edge(l,i);
    std::vector<int> s{0,1,2,3}; // the sides that are an edge: with three named curves the shortest is the top of the patch, with two it has one at both ends
    if (!names.empty()) {
        if (around) names=times(std::move(names));
        auto length=[&](int i) { double d=0; for (P p:side[std::size_t(i)].p) d+=norm(p-side[std::size_t(i)].p.front()); return d; };
        while (s.size()>std::max<std::size_t>(names.size(),2)) s.erase(std::min_element(s.begin(),s.end(),[&](int i,int j) { return length(i)<length(j); }));
        require(names.size()==s.size(),"named boundary does not have the sides of its patch");
        // Both are the same closed chain in the same direction: only its starting place is open.
        const std::size_t n=s.size();
        std::size_t first=0;
        double best=1e300;
        for (std::size_t m=0;m<n;++m) {
            double d=0;
            for (std::size_t j=0;j<n;++j) d+=norm(side[std::size_t(s[j])].p.front()-names[(j+m)%n].p.front());
            if (d<best) { best=d; first=m; }
        }
        for (std::size_t j=0;j<n;++j) {
            Curve& k=side[std::size_t(s[j])];
            const Curve& q=names[(j+first)%n];
            k.a=q.a; k.b=q.b; k.id=q.id;
        }
    }
    auto& v=fields.emplace_back();
    v.patch=l; v.complete=true; v.around=around;
    auto& r=v.loops.emplace_back();
    for (int i:s) {
        int id=v.side[std::size_t(i)]=edge_number(side[std::size_t(i)]);
        if (id) r.push_back(around?-id:id);
    }
    if (around) std::reverse(r.begin(),r.end());
    require(!r.empty(),"completely degenerate patch");
}
void Solid::trim(const Patch& l,const Loop& outer,const std::vector<Loop>& holes,bool around) {
    l.check();
    auto& v=fields.emplace_back();
    v.patch=l; v.around=around;
    limit(v,outer);
    for (auto& hole:holes) limit(v,hole);
    close_poles(v);
}
// A side of the patch within the resolution of a vertex of the face is that vertex, unless an edge runs between two named points there.
// Other programs write the apex of a cone with control points rounding apart: the boundary then jumps along a side that is a point to
// the solid but not to the patch, and the measurement missed the region behind it without noticing.
void Solid::close_poles(Field& v) const {
    auto& p=v.patch.p;
    const std::size_t m=p.size(),n=p.front().size();
    for (int side=0;side<4;++side) {
        auto at=[&](std::size_t i)->P& { return side==0?p[0][i]:side==1?p[m-1][i]:side==2?p[i][0]:p[i][n-1]; };
        const std::size_t count=side<2?n:m;
        double spread=0;
        for (std::size_t i=1;i<count;++i) spread=std::max(spread,norm(at(i)-at(0)));
        if (spread==0 || spread>tol) continue;
        std::vector<Id> near;
        for (auto& loop:v.loops) for (int id:loop) {
            const auto& e=edges[std::size_t(std::abs(id)-1)];
            for (Id a:{e.a,e.b})
                if (norm(points[a]-at(0))<=2*tol && std::find(near.begin(),near.end(),a)==near.end()) near.push_back(a);
        }
        if (near.size()==1) for (std::size_t i=0;i<count;++i) at(i)=points[near.front()];
    }
}
void Solid::face(const Loop& outer,const std::vector<Loop>& holes) {
    auto& v=fields.emplace_back();
    limit(v,outer);
    for (auto& hole:holes) limit(v,hole);
    v.c=outer.front().p.front();
    P n{};
    for (auto& k:outer) {
        P a=k.p.front()-v.c;
        for (int i=1;i<=16;++i) {
            P b=k(i/16.)-v.c;
            n=n+cross(a,b);
            a=b;
        }
    }
    require(norm(n)>1e-16,"no normal for planar loop");
    v.n=n/norm(n);
    for (auto& loop:v.loops) for (int id:loop)
        for (P p:edges[std::abs(id)-1].curve.p)
            require(std::abs(dot(v.n,p-v.c))<=tol,"edge off the planar surface");
}
void Solid::cylinder(P c,P axis,double r,const Loop& outer,bool around) {
    require(norm(axis)>0 && r>0,"invalid cylinder");
    auto& v=fields.emplace_back();
    v.c=c; v.n=axis/norm(axis); v.radius=r; v.around=around;
    limit(v,outer);
    for (auto& k:outer) for (int i=0;i<=32;++i)
        require(std::abs(norm(cross(k(i/32.)-c,v.n))-r)<tol,"edge off the cylinder");
}

void Solid::check() const {
    require(!fields.empty(),"no free shell");
    std::vector<Id> forward(edges.size(),none),back=forward,group(fields.size());
    std::iota(group.begin(),group.end(),0);
    auto locate=[&](Id i){while (group[i]!=i) i=group[i]; return i;};
    for (Id j=0;j<fields.size();++j) for (auto& loop:fields[j].loops) {
        Id begin=none,end=none;
        for (int id:loop) {
            auto i=std::abs(id)-1;
            auto& e=edges.at(i);
            Id a=id>0?e.a:e.b;
            if (begin==none) begin=a;
            else require(end==a,"edges in loop do not connect");
            end=id>0?e.b:e.a;
            auto& side=(id>0?forward:back)[i];
            if (side!=none && environment_set("WKERN_ROUND_TRACE")) {
                const P a=edges[i].curve.p.front(),b=edges[i].curve.p.back();
                std::fprintf(stderr,"check: edge %zu (%g,%g,%g)-(%g,%g,%g) in face %zu and %zu in the same sense\n",std::size_t(i),
                             a.x,a.y,a.z,b.x,b.y,b.z,std::size_t(side),std::size_t(j));
            }
            require(side==none,"edge used twice in the same sense");
            side=j;
        }
        require(begin!=none && begin==end,"open boundary in free shell");
        // Two straight edges between the same points are one segment: corners closer together than points are told apart became one.
        const bool flat=!fields[j].patch.gu && !fields[j].radius;
        require(!flat || loop.size()>2 || std::any_of(loop.begin(),loop.end(),[&](int id) { return edges[std::size_t(std::abs(id)-1)].curve.g>1; }),
                "planar face with fewer than three straight edges: the solid is too thin there to tell its corners apart");
    }
    for (std::size_t i=0;i<edges.size();++i) {
        require(forward[i]!=none && back[i]!=none,"edge without opposite edge in free shell");
        group[locate(forward[i])]=locate(back[i]);
    }
    Id begin=0;
    for (std::size_t j=0;j<=cavities.size();++j) {
        Id end=j<cavities.size()?cavities[j]:Id(fields.size());
        require(begin<end && end<=fields.size(),"invalid shell boundary");
        if (!(parts && cavities.empty())) for (Id i=begin;i<end;++i) require(locate(i)==locate(begin),"several separate shells");
        require(locate(begin)>=begin && locate(begin)<end,"cavity shares an edge with another shell");
        begin=end;
    }
}

// A face whose edges all run back along themselves has no area: a ring or strip narrower than the resolution, of which both sides
// became the same edge. Without it its neighbors meet there. Not so on a patch that closes on itself (a whole sphere with its seam).
// If two planar faces then have the same edges, nothing is left between them and the solid itself is that thin.
bool Solid::drop_collapsed() {
    auto planar=[](const Field& v) { return !v.patch.gu && !v.radius; };
    auto net=[](const Field& v) {
        std::map<int,int> n; // edge number -> uses along minus uses against the curve
        for (auto& loop:v.loops) for (int id:loop) if (const int i=std::abs(id); !(n[i]+=id>0?1:-1)) n.erase(i);
        return n;
    };
    // The patch between two opposite sides: thin when no control point is further than the resolution from the first side, closed when
    // the last side is back there and the patch goes away from it in between.
    enum class Between { open,closed,thin };
    auto between=[](const Patch& l,bool along_u) {
        const std::size_t m=l.p.size(),n=l.p.front().size(),last=(along_u?m:n)-1;
        auto off=[&](std::size_t row) {
            double d=0;
            for (std::size_t k=0;k<(along_u?n:m);++k) d=std::max(d,along_u?norm(l.p[row][k]-l.p[0][k]):norm(l.p[k][row]-l.p[k][0]));
            return d;
        };
        if (off(last)>tol) return Between::open;
        for (std::size_t i=1;i<last;++i) if (off(i)>tol) return Between::closed;
        return Between::thin;
    };
    auto collapsed=[&](const Field& v) {
        if (!net(v).empty()) return false;
        if (!v.patch.gu) return true;
        const Between a=between(v.patch,true),b=between(v.patch,false);
        return a==Between::thin || b==Between::thin || (!v.complete && a==Between::open && b==Between::open);
    };
    const auto end=std::remove_if(fields.begin(),fields.end(),collapsed);
    if (end==fields.end()) return false;
    require(cavities.empty(),"solid with a cavity: a face is too thin there to tell its edges apart");
    fields.erase(end,fields.end());
    std::set<std::map<int,int>> seen;
    for (auto& v:fields) if (planar(v)) {
        auto n=net(v),turned=n;
        for (auto& [i,s]:turned) s=-s;
        require(!seen.count(turned),"two planar faces with the same edges: the solid is too thin there to tell its corners apart");
        seen.insert(n);
    }
    return true;
}

void Solid::scale(double factor,P center) {
    require(factor>0 && std::isfinite(factor),"positive scale factor expected");
    auto set=[&](P& p) {
        p=center+(p-center)*factor;
        require(std::isfinite(norm(p)),"scale out of computing range");
    };
    for (P& p:points) set(p);
    for (auto& e:edges) for (P& p:e.curve.p) set(p);
    for (auto& v:fields) {
        set(v.c);
        v.radius*=factor;
        if (v.turned) set(*v.turned);
        for (auto& row:v.patch.p) for (P& p:row) set(p);
        if (v.analytic) {
            auto a=*v.analytic;
            set(a.o); a.r*=factor;
            if (a.kind==4) a.k*=factor; // torus: large radius
            v.analytic=std::make_shared<const Analytic>(a);
        }
    }
    deviation*=factor;
}

void Solid::move(P by) {
    auto add=[&](P& p) { p=p+by; };
    for (P& p:points) add(p);
    for (auto& e:edges) for (P& p:e.curve.p) add(p);
    for (auto& v:fields) {
        add(v.c);
        if (v.turned) add(*v.turned);
        for (auto& row:v.patch.p) for (P& p:row) add(p);
        if (v.analytic) {
            auto a=*v.analytic;
            add(a.o);
            v.analytic=std::make_shared<const Analytic>(a);
        }
    }
}

void Solid::stretch(P f) {
    require(f.x>0 && f.y>0 && f.z>0 && std::isfinite(norm(f)),"positive stretch factors expected");
    if (f.x==f.y && f.x==f.z) return scale(f.x);
    auto set=[&](P& p) { p={p.x*f.x,p.y*f.y,p.z*f.z}; };
    auto turn=[&](P& n) { n={n.x/f.x,n.y/f.y,n.z/f.z}; n=n/norm(n); }; // a normal goes with the inverse transpose
    for (P& p:points) set(p);
    for (auto& e:edges) for (P& p:e.curve.p) set(p);
    for (auto& v:fields) {
        require(v.radius==0,"stretch: a cylinder without a patch");
        set(v.c);
        if (!v.patch.gu) turn(v.n);
        if (v.turned && f.x==f.y) set(*v.turned); else v.turned.reset();
        for (auto& row:v.patch.p) for (P& p:row) set(p);
        if (v.analytic && v.analytic->kind==0) {
            auto a=*v.analytic;
            set(a.o); turn(a.z); set(a.x); a.x=a.x/norm(a.x);
            v.analytic=std::make_shared<const Analytic>(a);
        } else v.analytic=nullptr; // no longer a surface of revolution
    }
    deviation*=std::max({f.x,f.y,f.z});
}
}
