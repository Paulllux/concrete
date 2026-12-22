#include "features/feature_model.h"
#include <utility>

// Prisms with a non-convex outline. All profiles run with the material on the left, also those of through and
// blind recesses.
namespace wkern::feat {
namespace {
using Path=std::vector<P>;
using Index=std::size_t;
Loop sense(Loop l,int sign) { return sign>0?std::move(l):times(std::move(l)); }
R part_area(const Path& p,const P& e) {
    R a;
    for (Index i=0;i<p.size();++i)
        a=a+dot(cross(p[i],p[(i+1)%p.size()]),e);
    return a/2;
}

// Divide the projection of the boxes along all x and y lines and follow the boundary of the occupied cells. A
// contact in a point is not regular.
std::vector<Path> perimeters(const Ops& ops,Index n,int k) {
    const int x=(k+1)%3,y=(k+2)%3;
    auto grid=[&](int a) {
        std::vector<R> t;
        for (Index i=0;i<n;++i) {
            t.push_back(ops[i].angle[a]);
            t.push_back(ops[i].angle[a]+ops[i].sizes[a]);
        }
        std::stable_sort(t.begin(),t.end());
        t.erase(std::unique(t.begin(),t.end()),t.end());
        return t;
    };
    const auto u=grid(x),v=grid(y);
    const auto w=u.size(),h=v.size();
    std::vector<bool> occupied(w*h);
    for (Index j=0;j+1<h;++j) for (Index i=0;i+1<w;++i) {
        bool b=false;
        for (Index a=0;a<n;++a) {
            auto& o=ops[a];
            bool in=o.angle[x]<=u[i] && o.angle[x]+o.sizes[x]>=u[i+1] &&
                    o.angle[y]<=v[j] && o.angle[y]+o.sizes[y]>=v[j+1];
            if (o.kind=="intersect") b=b && in;
            else if (in) b=o.kind!="subtract";
        }
        occupied[j*w+i]=b;
    }
    const Index ending=w*h;
    std::vector<Index> follow(ending,ending);
    auto branch=[&](Index a,Index b) {
        require(follow[a]==ending,"prism with point contact");
        follow[a]=b;
    };
    for (Index j=0;j+1<h;++j) for (Index i=0;i+1<w;++i) {
        const auto a=j*w+i;
        if (!occupied[a]) continue;
        if (!j || !occupied[a-w]) branch(a,a+1);
        if (!occupied[a+1]) branch(a+1,a+w+1);
        if (!occupied[a+w]) branch(a+w+1,a+w);
        if (!i || !occupied[a-1]) branch(a+w,a);
    }
    std::vector<Path> out;
    for (Index a=0;a<ending;++a) if (follow[a]!=ending) {
        std::vector<Index> row;
        Index i=a;
        do {
            require(i<ending && follow[i]!=ending,"interrupted prism outline");
            row.push_back(i);
            i=std::exchange(follow[i],ending);
        } while (i!=a);
        auto& p=out.emplace_back();
        for (Index j=0;j<row.size();++j) {
            auto b=row[j];
            if (row[(j+1)%row.size()]+row[(j+row.size()-1)%row.size()]==2*b) continue;
            p.push_back(axis(x)*u[b%w]+axis(y)*v[b/w]);
        }
    }
    require(!out.empty(),"prism outline without edges");
    return out;
}

// For non-adjacent pieces the free distance is proven beforehand. For sharp joins on a rectangular grid the
// maximum norm holds.
R distance2(const P& p,const P& a,const P& b) {
    P v=b-a;
    R t=dot(p-a,v)/dot(v,v);
    P h=p-(a+v*std::clamp(t,R(0),R(1)));
    return dot(h,h);
}
void space(const Path& p,const P& e,R d,bool orthogonal) {
    Index n=p.size();
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (!i && j+1==n) continue;
        const auto &a=p[i],&b=p[i+1],&c=p[j],&f=p[(j+1)%n];
        bool away=false;
        for (int k=0;k<3;++k)
            if (std::max(a[k],b[k])+2*d<std::min(c[k],f[k]) ||
                std::max(c[k],f[k])+2*d<std::min(a[k],b[k])) away=true;
        if (away) continue;
        auto flank=[&](const P& l,const P& r,const P& x,const P& y) {
            return sign(dot(e,cross(r-l,x-l)))*sign(dot(e,cross(r-l,y-l)))>0;
        };
        require(!orthogonal && (flank(a,b,c,f) || flank(c,f,a,b)) &&
            std::min({distance2(a,c,f),distance2(b,c,f),distance2(c,a,b),distance2(f,a,b)})>4*d*d,
            "distance between non-adjacent prism edges too small");
    }
}

struct Angle {
    P p,u,v,m;                 // point, incoming and outgoing normal, miter at s=1
    int q;                     // convex +1, concave -1
    R r,half,t;                // radius, half turning angle, its tangent
};
struct Head {
    P a,b,c;                   // start, end and center of an arc
    R r;
};
using Slice=std::vector<Head>;
struct Profile {
    P e;
    std::vector<Angle> h;
    R A,L;
    Profile(const Path& p,P axis_direction):e(axis_direction),A(part_area(p,e)) {
        const auto n=p.size();
        require(n>=3 && A!=0,"degenerate prism profile");
        for (Index i=0;i<n;++i) {
            P a=p[i]-p[(i+n-1)%n],b=p[(i+1)%n]-p[i];
            R det=dot(e,cross(a,b)),in=dot(a,b);
            int q=sign(det);
            require(q!=0,"flat or reversing corner in prism profile");
            auto u=cross(one(a),e),v=cross(one(b),e);
            R t=det/(norm(a)*norm(b)+in);
            h.push_back({p[i],u,v,(u+v)/(1+dot(u,v)),q,0,atan(t),t});
            L=L+norm(b);
        }
    }
    Index n() const { return h.size(); }
    Index after(Index i) const { return (i+1)%n(); }
    Slice slice(R s,R z,bool round=true) const {
        Slice out;
        for (auto& f:h) {
            const R r=f.r+f.q*s;
            const auto o=f.p+z*e;
            if (round && r>0) {
                P c=o-f.q*f.r*f.m;
                out.push_back({c+f.q*r*f.u,c+f.q*r*f.v,c,r});
            } else {
                P p=o+s*f.m;
                out.push_back({p,p,p,0});
            }
        }
        for (Index i=0;i<n();++i)
            require(dot(out[after(i)].a-out[i].b,h[after(i)].p-h[i].p)>0,
                "side face of prism vanished");
        return out;
    }
    // Every miter corner contributes tan(theta/2) to the quadratic coefficient. For a fillet the sector
    // replaces the two triangles. A(s)=a+b*s+c*s² and the outline is A'(s).
    struct Sizes {
        R a,b,c;
        R area(R s) const { return a+s*(b+s*c); }
        R length(R s) const { return b+2*s*c; }
    };
    Sizes sizes(R s,bool round=true) const {
        Sizes m{A,L,0};
        for (auto& f:h) {
            m.c=m.c+f.t;
            if (round && f.r+f.q*s>0) {
                R g=f.t-f.half;
                m.a=m.a-g*f.r*f.r;
                m.b=m.b-2*f.q*g*f.r;
                m.c=m.c-g;
            }
        }
        return m;
    }
};
Loop loop(const Slice& v) {
    Loop l;
    for (auto& x:v) {
        if (x.r>0) l.push_back(arc(x.a,x.c));
        l.push_back(x.b);
    }
    return l;
}
// Straight part between two z levels. For a wall of a cavity the loops and the contribution to the volume
// reverse together.
void hull(Model& m,const Profile& p,R s,R z,R height,int direction=1,bool round=true) {
    require(height>0,"prism without straight height");
    const auto v=p.slice(s,z,round);
    const auto h=p.e*height;
    for (Index i=0;i<v.size();++i) {
        const auto &x=v[i],&y=v[p.after(i)];
        m.face(sense({x.b,y.a,y.a+h,x.b+h},direction));
        if (x.r>0)
            m.cylinder(sense({arc(x.a,x.c),x.b,arc(x.b+h,x.c+h),x.a+h},direction),x.c,p.e,x.r);
    }
    auto a=p.sizes(s,round);
    m.area=m.area+height*a.length(s);
    m.volume=m.volume+direction*height*a.area(s);
}

// The end of a grown prism. At height u the planar offset is s=sqrt(d²-u²). In a concave, sharp corner two
// cylinders intersect on an ellipse in the bisector plane.
Loop end_band(Model& m,const Profile& p,R z,int upper,R d,int direction=1) {
    const auto a=p.slice(d,z),b=p.slice(0,z+upper*d);
    const int sense_loop=upper*direction;
    auto edge=[&](Index i,bool forward) {
        P o=p.h[i].p+z*p.e;
        P x=forward?a[i].a:b[i].b;
        if (p.h[i].q<0 && p.h[i].r==0) return ellipse(x,o);
        return arc(x,forward?b[i].a-upper*d*p.e:b[i].b-upper*d*p.e);
    };
    for (Index i=0;i<p.n();++i) {
        Index j=p.after(i);
        m.cylinder(sense({a[i].b,edge(j,true),b[j].a,edge(i,false)},sense_loop),
                    p.h[i].p+z*p.e,p.h[j].p-p.h[i].p,d);
        auto& f=p.h[i];
        if (a[i].r==0 && b[i].r==0) continue;
        require(f.q>0 || f.r>=d,"torus edge past the axis");
        auto o=b[i].c-upper*d*p.e;
        Loop l;
        if (a[i].r>0) l.push_back(arc(a[i].a,a[i].c));
        l.push_back(arc(a[i].b,b[i].b-upper*d*p.e));
        if (b[i].r>0) l.push_back(arc(b[i].b,b[i].c));
        l.push_back(arc(b[i].a,b[i].a-upper*d*p.e));
        if (f.r==0) m.sphere(sense(l,sense_loop),o,d);
        else m.torus(sense(l,sense_loop),o,p.e,f.r,d);
    }
    const auto size=p.sizes(d/2);
    m.volume=m.volume+direction*d*(size.a+pi()*d*size.b/4+2*d*d*size.c/3);
    m.area=m.area+d*(pi()*size.b/2+2*d*size.c);
    return sense(loop(b),sense_loop);
}

void offset(Model& m,const Profile& p,R z,R h,R d,bool cut,const Profile* hole=nullptr,R floor_slab=0) {
    if (cut || d<0) {
        require(!hole,"sharp or shrinking offset with hole");
        hull(m,p,d,z-d,h+2*d,1,!cut);
        for (int k:{-1,1})
            m.face(sense(loop(p.slice(d,k<0?z-d:z+h+d,!cut)),k));
        m.area=m.area+2*p.sizes(d,!cut).area(d);
        return;
    }
    hull(m,p,d,z,h);
    auto lower=end_band(m,p,z,-1,d);
    auto upper=end_band(m,p,z+h,1,d);
    m.area=m.area+2*p.sizes(0).area(0);
    if (!hole) {
        m.face(lower);
        m.face(upper);
        return;
    }
    // The hole runs opposite. Its two bands and straight lateral thus subtract volume while the area stays
    // positive.
    const bool through=floor_slab<=z;
    auto& q=*hole;
    auto high=end_band(m,q,z+h,1,d);
    m.face(upper,{high});
    m.area=m.area+q.A;
    if (through) {
        hull(m,q,d,z,h);
        auto low=end_band(m,q,z,-1,d);
        m.face(lower,{low});
        m.area=m.area+q.A;
    } else {
        const R u=floor_slab+d;
        hull(m,q,d,u,z+h-u);
        m.face(lower);
        m.face(times(loop(q.slice(d,u))));
        m.area=m.area-q.sizes(d).area(d);
    }
}

// Planar projection of a prism along a positive main axis.
struct Base {
    Path p,hole;
    int k=2;
    R z,h,floor_slab;
    P e;
};
bool project(Base& b,const Ops& ops,Index n) {
    if (!n || n>32) return false;
    auto& a=ops.front();
    if (a.kind!="base" || a.rotate) return false;
    if (n==1 && a.shape.compare(0,6,"prism_")==0) {
        b.k=a.axis;
        b.e=axis(b.k);
        b.z=a.angle[b.k];
        b.floor_slab=b.z;
        b.h=a.length;
        for (auto& v:a.profile) {
            P p{};
            int j=0;
            for (int i=0;i<3;++i) if (i!=b.k) p[i]=v[j++];
            b.p.push_back(p);
        }
        if (part_area(b.p,b.e)<0) std::reverse(b.p.begin(),b.p.end());
        return true;
    }
    if (n<2) return false;
    for (Index i=0;i<n;++i) {
        auto& o=ops[i];
        if (o.shape!="box" || o.rotate || (i && o.kind!="add" && o.kind!="subtract" && o.kind!="intersect")) return false;
    }
    for (int k:{2,1,0}) {
        b.z=a.angle[k]; b.h=a.sizes[k]; b.floor_slab=b.z;
        bool past=true;
        for (Index i=1;i<n;++i) {
            const auto& o=ops[i];
            if (o.kind=="add") {
                if (o.angle[k]!=b.z || o.sizes[k]!=b.h) past=false;
            } else {
                if (o.angle[k]+o.sizes[k]<b.z+b.h) past=false;
                if (o.angle[k]>b.z) {
                    if (o.kind!="subtract" || n!=2 || o.angle[k]>=b.z+b.h) past=false;
                    b.floor_slab=o.angle[k];
                }
            }
        }
        if (!past) continue;
        auto p=perimeters(ops,n,k);
        b.e=axis(k); b.k=k;
        if (p.size()>2) return false;
        b.p=std::move(p[0]);
        if (p.size()==2) {
            b.hole=std::move(p[1]);
            if (part_area(b.hole,b.e)>0 || part_area(b.p,b.e)<0) return false;
        }
        if (b.floor_slab>b.z && b.hole.empty()) continue;
        return true;
    }
    return false;
}

// Test all designated faces, including double points on one face.
bool interior(const Base& b,P x,R margin=0) {
    bool inner=false;
    const int u=(b.k+1)%3,v=(b.k+2)%3;
    x[b.k]=0;
    for (Index i=0;i<b.p.size();++i) {
        const auto &a=b.p[i],&c=b.p[(i+1)%b.p.size()];
        if (distance2(x,a,c)<=margin*margin) return false;
        if ((a[v]>x[v])!=(c[v]>x[v]) && x[u]<a[u]+(x[v]-a[v])*(c[u]-a[u])/(c[v]-a[v]))
            inner=!inner;
    }
    return inner;
}
bool open_top(const Base& b,const Op& o,R margin=0) {
    if (o.points.empty()) return false;
    for (auto& x:o.points) if (x[b.k]!=b.z+b.h || !interior(b,x,margin)) return false;
    return true;
}
Index side_face(const Path& p,P x,int k,R z,R h) {
    if (x[k]<=z || x[k]>=z+h) return p.size();
    x[k]=0;
    for (Index i=0;i<p.size();++i) {
        const P &a=p[i],&c=p[(i+1)%p.size()];
        if (dot(x-a,x-c)<0 && distance2(x,a,c)==0) return i;
    }
    return p.size();
}
bool all_sides(const Base& b,const Path& p,const Op& o) {
    std::vector<bool> seen(p.size());
    for (auto& x:o.points) {
        auto i=side_face(p,x,b.k,b.floor_slab,b.z+b.h-b.floor_slab);
        if (i==p.size()) return false;
        seen[i]=true;
    }
    return std::all_of(seen.begin(),seen.end(),[](bool y){return y;});
}

void tray(Model& m,const Base& b,const Profile& p,const Op& o) {
    R z=b.z,h=b.h,d=o.d;
    hull(m,p,0,z,h);
    hull(m,p,-d,z+d,h-d,-1,!o.cut);
    m.face(times(loop(p.slice(0,z))));
    m.face(loop(p.slice(-d,z+d,!o.cut)));
    m.face(loop(p.slice(0,z+h)),{times(loop(p.slice(-d,z+h,!o.cut)))});
    m.area=m.area+2*p.A;
}

bool edge_choice(const Op& o,Index& count,const P& a,const P& b) {
    for (Index i=0;i<o.edges.size();++i) {
        auto& r=o.edges[i];
        bool good=true;
        for (int k=0;k<3;++k)
            if (std::min(a[k],b[k])!=std::min(r[0][k],r[1][k]) ||
                std::max(a[k],b[k])!=std::max(r[0][k],r[1][k])) good=false;
        if (good) {
            ++count;
            return true;
        }
    }
    return false;
}
bool convex_edges(const Base& b,const Profile& p,const Op& o) {
    Index chosen=0;
    for (Index i=0;i<p.n();++i) {
        const auto a=p.h[i].p+b.z*b.e,c=p.h[p.after(i)].p+b.z*b.e,dh=b.h*b.e;
        if (!edge_choice(o,chosen,a,c) || !edge_choice(o,chosen,a+dh,c+dh)) return false;
        if (p.h[i].q>0 && !edge_choice(o,chosen,a,a+dh)) return false;
    }
    return chosen==o.edges.size();
}

// Opening with a sphere. After erosion the convex corners stay sharp and the concave corners get radius d. In
// the end bands that radius returns exactly to zero, in a point on a horn torus.
Profile kernel_profile(const Profile& p,R d) {
    Path v;
    for (auto& f:p.h) v.push_back(f.p-d*f.m);
    Profile q(v,p.e);
    for (Index i=0;i<p.n();++i) q.h[i].r=std::max(R(0),p.h[i].r-p.h[i].q*d);
    return q;
}

// Draft of all sides of a straight profile. For a coincident surface every straight edge is first cut into the
// same parts. Opposite parts vanish in pairs above the closing height.
struct Segment { P a,b; };
Path split(const Path& p,Index i) {
    auto a=p[i],b=p[(i+1)%p.size()];
    Path q{a};
    for (auto& x:p) if (dot(x-a,x-b)<0 && distance2(x,a,b)==0) q.push_back(x);
    std::stable_sort(q.begin(),q.end(),[&](auto& l,auto& r){ return dot(l-r,b-a)<0; });
    q.erase(std::unique(q.begin(),q.end()),q.end());
    return q;
}
Path rest_profile(const Path& p) {
    std::vector<Segment> parts;
    for (Index i=0;i<p.size();++i) {
        auto q=split(p,i);
        q.push_back(p[(i+1)%p.size()]);
        for (Index j=1;j<q.size();++j) {
            if (q[j-1]==q[j]) continue;
            auto it=std::find_if(parts.begin(),parts.end(),[&](auto& s){return s.b==q[j-1] && s.a==q[j];});
            if (it==parts.end()) parts.push_back({q[j-1],q[j]});
            else parts.erase(it);
        }
    }
    Path out;
    if (parts.empty()) return out;
    P x=parts.front().a;
    while (!parts.empty()) {
        auto it=std::find_if(parts.begin(),parts.end(),[&](auto& s){return s.a==x;});
        require(it!=parts.end() && std::count_if(parts.begin(),parts.end(),[&](auto& s){return s.a==x;})==1,
            "draft splits into more than one profile");
        out.push_back(x);
        x=it->b;
        parts.erase(it);
    }
    require(x==out.front(),"open remaining profile in draft");
    return out;
}

// Upper bound for the displacement of all vertices per unit of normal displacement. By interpolation it holds
// on the whole edge.
R margin_miter(const Path& displacement,R d) {
    R factor=1;
    for (auto& v:displacement) {
        while (dot(v,v)>factor*factor) {
            require(factor<1048576,"miter too sharp in prism profile");
            factor=2*factor;
        }
    }
    return factor*d;
}

// Draft of separate straight walls, also with oblique corners in the ground plane. The topology must stay the
// same over the whole interval.
void prism_draft(Model& m,const Base& b,const Profile& p,const Op& o) {
    const P e=b.e;
    int sense=sign(o.direction[b.k]);
    require(sense && o.direction==e*o.direction[b.k],"pull direction differs from the prism axis");
    std::vector<int> choice(p.n());
    for (auto& x:o.points) {
        auto i=side_face(b.p,x,b.k,b.z,b.h);
        require(i<p.n(),"point outside the side face of the prism");
        choice[i]=1;
    }
    Path v;
    for (Index i=0;i<p.n();++i) {
        auto& f=p.h[i];
        int a=choice[(i+p.n()-1)%p.n()],c=choice[i];
        R t=dot(f.u,f.v);
        // The two equations for every new vertex are u·v_i = a and v·v_i = c in the plane of the profile.
        v.push_back(((a-c*t)*f.u+(c-a*t)*f.v)/(1-t*t));
    }
    auto h=o.angle_degrees;
    R t=abs(h)==45?R(sign(h)):tan(h*pi()/180);
    auto z0=b.z,z1=b.z+b.h,n=o.neutral[b.k];
    auto distance=[&](R z) {
        R u=sense*(z-n);
        return o.separation && u<0?R(0):(-u*t);
    };
    R d=abs(t)*std::max(abs(z0-n),abs(z1-n));
    space(b.p,e,margin_miter(v,d),false);
    auto row=[&](R z) {
        Path q;
        for (Index i=0;i<p.n();++i) q.push_back(b.p[i]+e*z+v[i]*distance(z));
        for (Index i=0;i<p.n();++i) {
            auto j=p.after(i);
            require(dot(q[j]-q[i],b.p[j]-b.p[i])>0,"draft reaches a neighboring wall");
        }
        return q;
    };
    auto low=row(z0);
    m.face(times(polygon(low)));
    m.area=m.area+part_area(low,e);
    auto band=[&](R until) {
        Path high=row(until),middle;
        for (Index i=0;i<p.n();++i) {
            auto j=p.after(i);
            m.face({low[i],low[j],high[j],high[i]});
            middle.push_back((low[i]+high[i])/2);
            P base=low[j]-low[i]+high[j]-high[i];
            m.area=m.area+norm(cross(base,high[i]-low[i]))/2;
        }
        // The section varies quadratically. Simpson is exact here.
        m.volume=m.volume+(until-z0)*(part_area(low,e)+4*part_area(middle,e)+part_area(high,e))/6;
        low=std::move(high);
        z0=until;
    };
    if (o.separation && n>z0 && n<z1) band(n);
    band(z1);
    m.face(polygon(low));
    m.area=m.area+part_area(low,e);
}
void draft(Model& m,const Base& b,const Op& o) {
    const bool hole=!b.hole.empty();
    R z=b.floor_slab,end=b.z+b.h;
    const P e=b.e;
    R angle=o.angle_degrees;
    require(angle>0 && angle<90 && o.neutral[b.k]==z && !o.separation &&
        o.direction[b.k]>0 && o.direction==e*o.direction[b.k],
        "draft on prism requires neutral plane on bottom and positive axis");
    Path v=hole?b.hole:b.p;
    require(all_sides(b,v,o),"not all sides chosen for draft");
    if (hole) {
        require(z>b.z,"draft of through hole");
        Profile outer(b.p,e);
        hull(m,outer,0,b.z,b.h);
        m.face(times(loop(outer.slice(0,b.z))));
        m.area=m.area+2*outer.A;
    }
    const R t=angle==45?R(1):tan(angle*pi()/180);
    const R stretch=root(1+t*t);
    auto cap=[&](const Path& path,R level) {
        Loop l;
        for (auto& x:path) l.push_back(x+level*e);
        return l;
    };
    m.face(times(cap(v,z)));
    m.area=m.area+abs(part_area(v,e));
    for (int step=0;step<16;++step) {
        Profile p(v,e);
        R d=t*(end-z);
        bool slot=true;
        for (auto& a:p.h) for (auto& c:p.h) {
            if (dot(a.v,c.v)!=-1) continue;
            R stop=dot(a.v,a.p-c.p)/2;
            if (stop>0 && stop<=d) { d=stop; slot=false; }
        }
        // Up to the next oncoming line the order of the x or y surfaces cannot change.
        const R h=d/t;
        auto size=p.sizes(0,false);
        m.volume=m.volume+h*(size.a-d*size.b/2+size.c*d*d/3);
        m.area=m.area+stretch*h*(size.b-size.c*d);
        Path q;
        for (auto& f:p.h) q.push_back(f.p-d*f.m);
        if (hole) {
            for (auto& x:q) require(interior(b,x),"draft touches outer wall");
            require(b.p.size()==4 && v.size()==4,"draft of non-rectangular pocket");
        }
        for (Index i=0;i<p.n();++i) {
            Index j=p.after(i);
            Loop l{v[i]+z*e,v[j]+z*e};
            if (slot) l.push_back(q[j]+(z+h)*e);
            else {
                auto row=split(q,i);
                row.push_back(q[j]);
                if (row.front()!=row.back()) row.erase(row.begin());
                else row.pop_back();
                for (auto it=row.rbegin();it!=row.rend();++it) l.push_back(*it+(z+h)*e);
            }
            if (slot || q[i]!=q[j]) l.push_back(q[i]+(z+h)*e);
            m.face(std::move(l));
        }
        if (slot) {
            if (hole) m.face(cap(b.p,end),{cap(q,end)});
            else m.face(cap(q,end));
            m.area=m.area+part_area(q,e);
            return;
        }
        v=rest_profile(q);
        if (v.empty()) return;
        z=z+h;
        if (z==end) {
            m.face(cap(v,z));
            m.area=m.area+part_area(v,e);
            return;
        }
    }
    throw Unsupported("too many successive closings in draft");
}

// An opening in the step of an L covers only the common rectangle of both side walls. The shrunk and grown
// profiles have their end points shifted relative to each other in the opening plane.
bool step_wall(Model& m,const Base& b,const Profile& p,const Op& o) {
    if (!o.cut || o.points.empty()) return false;
    Index i=side_face(b.p,o.points.front(),b.k,b.z,b.h);
    if (i==p.n()) return false;
    for (auto& x:o.points) if (side_face(b.p,x,b.k,b.z,b.h)!=i) return false;
    Index j=p.after(i);
    if (p.h[i].q==p.h[j].q) return false;
    bool outer=o.side=="outside";
    auto d=o.d;
    auto set=[&](R s) {
        Path v;
        for (Index a=0;a<p.n();++a) {
            P x=p.h[a].p+s*p.h[a].m;
            if (a==i || a==j) x=x-s*p.h[i].v;
            v.push_back(x);
        }
        return v;
    };
    auto X=set(outer?d:R(0)),Y=set(outer?R(0):-d);
    auto z=b.z-(outer?d:R(0)),h=b.h+(outer?2*d:R(0));
    require(h>2*d,"step shell without inner space");
    auto e=b.e;
    int k=dot(X[j]-X[i],Y[j]-X[j])>0?1:-1;
    if (k<0) std::swap(i,j);
    auto A=X[i]+z*e,B=X[j]+z*e,C=Y[i]+z*e,D=Y[j]+z*e;
    P H=h*e,F=d*e,G=H-F;
    require(dot(B-A,B-C)>0,"step opening vanished");
    m.face(sense({A,B,B+F,C+F,C+G,B+G,B+H,A+H},k));
    m.face(sense({B+F,D+F,D+G,B+G},-k));
    m.area=m.area-2*norm(B-C)*(h-2*d);
    int s=1;
    for (auto v:{X,Y}) {
        R t=s>0?R(0):d;
        const auto low=e*(z+t),high=e*(z+h-t);
        Loop l,r;
        R perimeter;
        for (Index a=0;a<p.n();++a) {
            auto c=p.after(a);
            perimeter=perimeter+norm(v[c]-v[a]);
            l.push_back(v[a]+low);
            r.push_back(v[a]+high);
            if ((a==i && c==j) || (a==j && c==i)) {
                if (s<0) { l.push_back(B+F); r.push_back(B+G); }
                continue;
            }
            Loop wall{v[a]+low,v[c]+low};
            if (s>0 && c==j) { wall.push_back(B+F); wall.push_back(B+G); }
            wall.push_back(v[c]+high);
            wall.push_back(v[a]+high);
            if (s>0 && a==j) { wall.push_back(B+G); wall.push_back(B+F); }
            m.face(sense(wall,s));
        }
        m.face(sense(l,-s));
        m.face(sense(r,s));
        R area=part_area(v,e);
        m.area=m.area+2*area+perimeter*(h-2*t);
        m.volume=m.volume+s*area*(h-2*t);
        s=-1;
    }
    return true;
}

bool cap_choice(const Profile& p,const Op& o,R z) {
    auto s=p.slice(0,z);
    Index t=0;
    for (Index i=0;i<s.size();++i) {
        if (!edge_choice(o,t,s[i].b,s[p.after(i)].a)) return false;
        if (s[i].r>0 && !edge_choice(o,t,s[i].a,s[i].b)) return false;
    }
    return t==o.edges.size();
}

// Straight, linear transition between two parallel profiles. The arc in a concave corner grows in radius toward
// the chamfered cap.
Loop slanted_band(Model& m,const Profile& p,R z,int k,R d) {
    const auto a=p.slice(0,z),b=p.slice(-d,z+k*d);
    for (Index i=0;i<p.n();++i) {
        auto j=p.after(i);
        m.face(sense({a[i].b,a[j].a,b[j].a,b[i].b},k));
        m.cone(sense({arc(a[i].a,a[i].c),a[i].b,arc(b[i].b,b[i].c),b[i].a},k),
                a[i].c,-k*p.h[i].q*p.e,a[i].r,pi()/4);
    }
    const auto size=p.sizes(0);
    m.volume=m.volume+d*(size.a-size.b*d/2+size.c*d*d/3);
    m.area=m.area+root(2)*d*(size.b-d*size.c);
    return sense(loop(b),k);
}

bool sheet(Model& m,const Ops& ops) {
    bool open=ops.back().kind=="shell";
    if (ops.size()<Index(open?4:3)) return false;
    Index n=ops.size()-(open?3:2);
    const Op &first=ops[n],&second=ops[n+1],&o=ops.back();
    bool slanted=second.kind=="chamfer";
    if (first.kind!="fillet" || !first.course.empty() || !second.course.empty() ||
        (slanted?(open || second.with_angle || second.d!=second.d2):second.kind!="fillet")) return false;
    const R r=first.d,d=second.d;
    if (d>=r || (open && (o.side!="inside" || o.cut || o.d>=d))) return false;
    Base b;
    if (n==1 && ops[0].shape=="box" && !ops[0].rotate) {
        b.p=perimeters(ops,1,2).front(); b.e=axis(2); b.z=ops[0].angle[2]; b.h=ops[0].sizes[2];
    } else if (ops[0].shape!="box" || !project(b,ops,n) || !b.hole.empty()) return false;
    Profile p(b.p,b.e);
    Index t=0;
    for (auto& f:p.h) {
        if (!edge_choice(first,t,f.p+b.z*b.e,f.p+(b.z+b.h)*b.e)) return false;
        f.r=r;
    }
    if (t!=first.edges.size()) return false;
    space(b.p,b.e,r,true);
    int k=cap_choice(p,second,b.z)?-1:cap_choice(p,second,b.z+b.h)?1:0;
    if (!k || (open && (k>0 || !open_top(b,o,r)))) return false;
    auto q=kernel_profile(p,d);
    const R z=b.z+(k>0?b.h-d:d),z0=b.z+(k>0?R(0):d),end=b.z+(k>0?R(0):b.h);
    hull(m,p,0,z0,b.h-d);
    auto close=slanted?slanted_band(m,p,z,k,d):end_band(m,q,z,k,d);
    m.face(close);
    m.area=m.area+q.sizes(0).area(0);
    auto freeform=sense(loop(p.slice(0,end)),-k);
    m.area=m.area+p.sizes(0).area(0);
    if (open) {
        hull(m,p,-o.d,z0,b.h-d,-1);
        auto floor=end_band(m,q,z,k,d-o.d,-1);
        m.face(floor);
        m.face(freeform,{times(loop(p.slice(-o.d,end)))});
        m.area=m.area+q.sizes(0).area(0)-p.sizes(-o.d).area(-o.d);
    } else m.face(freeform);
    return true;
}

// Min boxes form a pocket. Check per corner whether the square correction and the cutting cylinder together
// give exactly a quarter arc.
bool rounded_pocket(Model& m,const Ops& ops) {
    if (ops.size()<5 || ops.front().shape!="box" || ops.front().rotate ||
        ops.back().kind!="fillet" || !ops.back().course.empty()) return false;
    auto& block=ops.front();
    auto& o=ops.back();
    R z=block.angle[2]+block.sizes[2],floor_slab=ops[1].angle[2],d=o.d;
    if (floor_slab<=block.angle[2] || z-floor_slab<=d) return false;
    Ops slice;
    Index i=1;
    for (;i+1<ops.size();++i) {
        auto& a=ops[i];
        if (a.shape!="box" || a.kind!="subtract" || a.rotate || ops[i+1].shape=="cyl") break;
        if (a.angle[2]!=floor_slab || a.angle[2]+a.sizes[2]<z) return false;
        for (int k:{0,1}) if (a.angle[k]<=block.angle[k] ||
            a.angle[k]+a.sizes[k]>=block.angle[k]+block.sizes[k]) return false;
        slice.push_back(a);
        slice.back().kind="add";
    }
    if (slice.empty() || slice.size()>16 || i+1>=ops.size() || ops[i+1].shape!="cyl") return false;
    auto l=perimeters(slice,slice.size(),2);
    if (l.size()!=1 || i+2*l.front().size()+1!=ops.size()) return false;
    auto e=axis(2);
    Profile p(l.front(),e);
    R maxr=0;
    for (;i+1<ops.size();i+=2) {
        const auto &a=ops[i],&c=ops[i+1];
        R r=c.radius;
        if (a.shape!="box" || a.rotate || c.shape!="cyl" || c.rotate || c.axis!=2 ||
            a.sizes[0]!=r || a.sizes[1]!=r || a.angle[2]!=floor_slab || c.angle[2]!=floor_slab ||
            c.length<z-floor_slab || a.sizes[2]<z-floor_slab ||
            (a.kind=="add" && a.sizes[2]!=z-floor_slab) || (c.kind=="add" && c.length!=z-floor_slab)) return false;
        int q=a.kind=="add"?1:-1;
        if ((q>0 && c.kind!="subtract") || (q<0 && (a.kind!="subtract" || c.kind!="add"))) return false;
        P angle=c.angle-floor_slab*e;
        auto it=std::find_if(p.h.begin(),p.h.end(),[&](auto& f){
            if (f.q!=q || f.r!=0 || f.p-q*r*f.m!=angle) return false;
            for (int k:{0,1}) if (std::min(f.p[k],angle[k])!=a.angle[k]) return false;
            return true;
        });
        if (it==p.h.end() || (q>0 && r<d)) return false;
        it->r=r;
        maxr=std::max(maxr,r);
    }
    space(l.front(),e,maxr,true);
    if (!cap_choice(p,o,floor_slab)) return false;
    Profile outer(perimeters(ops,1,2).front(),e);
    hull(m,outer,0,block.angle[2],block.sizes[2]);
    m.face(times(loop(outer.slice(0,block.angle[2]))));
    m.face(loop(outer.slice(0,z)),{times(loop(p.slice(0,z)))});
    hull(m,p,0,floor_slab+d,z-floor_slab-d,-1);
    auto kernel=kernel_profile(p,d);
    m.face(end_band(m,kernel,floor_slab+d,-1,d,-1));
    m.area=m.area+2*outer.A-p.sizes(0).area(0)+kernel.sizes(0).area(0);
    return true;
}

// A fillet along the axis replaces the intersection point of two support lines by a circular arc. Only the open
// part between the touch points counts.
void remove_arcs(Profile& p,const Base& b,const Op& edge,const Op& choice) {
    Index count=0;
    R margin;
    for (auto& f:p.h) if (edge_choice(edge,count,f.p+b.z*b.e,f.p+(b.z+b.h)*b.e)) {
        f.r=edge.d;
        margin=std::max(margin,f.r*abs(f.t)); // distance from corner to touch point
    }
    require(count && count==edge.edges.size(),"unknown lengthwise edge of prism");
    space(b.p,b.e,margin,false);
    auto v=p.slice(0,0);
    for (auto x:choice.points) {
        require(x[b.k]>b.z && x[b.k]<b.z+b.h,"choice outside the height of the prism");
        x[b.k]=0;
        Index found=p.n();
        for (Index i=0;i<p.n();++i) if (v[i].r>0) {
            const auto& k=v[i];
            P w=x-k.c;
            if (dot(w,w)==k.r*k.r && p.h[i].q*dot(b.e,cross(k.a-k.c,w))>0 &&
                p.h[i].q*dot(b.e,cross(w,k.b-k.c))>0) {
                require(found==p.n(),"ambiguous choice of prism fillet");
                found=i;
            }
        }
        require(found<p.n() && p.h[found].r>0,"unknown or double prism fillet");
        p.h[found].r=0;
    }
}

// The end points move linearly and the direction of a side stays the same. If both ends of the other side stay
// on the same side of that surface, there is no crossing on the way either.
void free_at_shift(const Path& p,const Path& q,const P& e) {
    const auto n=p.size();
    auto separated=[&](Index i,Index j) {
        P normal=cross(p[(i+1)%n]-p[i],e);
        int sense=sign(dot(normal,p[j]-p[i]));
        for (auto k:{j,(j+1)%n})
            if (sense*dot(normal,p[k]-p[i])<=0 || sense*dot(normal,q[k]-q[i])<=0) return false;
        return true;
    };
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (!i && j+1==n) continue;
        require(separated(i,j) || separated(j,i),"possible crossing when moving prism wall");
    }
}

Profile modify_walls(const Base& b,const Profile& p,const Op& o) {
    std::vector<bool> chosen(p.n());
    for (auto& x:o.points) {
        auto i=side_face(b.p,x,b.k,b.z,b.h);
        require(i<p.n() && !chosen[i],"unknown or double prism wall");
        chosen[i]=true;
    }
    const bool dmath=o.kind=="delete_faces";
    // On both sides of a notch the same plane can continue. The two pieces must lie in the same sense and
    // order.
    auto continuous=[&](const Segment& a,const Segment& c) {
        P u=a.b-a.a,v=c.b-c.a;
        return dot(u,v)>0 && dot(u,c.a-a.b)>0 &&
               dot(b.e,cross(u,v))==0 && dot(b.e,cross(u,c.a-a.b))==0;
    };
    std::vector<Segment> lines;
    for (Index i=0;i<p.n();++i) {
        P d{};
        if (chosen[i]) {
            if (dmath) continue;
            d=o.kind=="offset_faces"?o.d*p.h[i].v:o.shift;
            d[b.k]=0;
        }
        Segment line{b.p[i]+d,b.p[p.after(i)]+d};
        if (dmath && !lines.empty() && continuous(lines.back(),line)) lines.back().b=line.b;
        else lines.push_back(line);
    }
    if (dmath && lines.size()>1 && continuous(lines.back(),lines.front())) {
        lines.front().a=lines.back().a;
        lines.pop_back();
    }
    const Index n=lines.size();
    require(n>=3,"too few remaining prism walls");
    Path q;
    for (Index i=0;i<n;++i) {
        const auto &a=lines[(i+n-1)%n],&c=lines[i];
        const P u=a.b-a.a,v=c.b-c.a;
        R det=dot(b.e,cross(u,v));
        require(det!=0,"parallel surfaces next to removed prism walls");
        const P x=a.a+u*(dot(b.e,cross(c.a-a.a,v))/det);
        if (dmath) require(dot(x-a.b,u)>=0 && dot(x-c.a,v)<=0,"prism walls do not close by extension");
        q.push_back(x);
    }
    for (Index i=0;i<n;++i)
        require(dot(q[(i+1)%n]-q[i],lines[i].b-lines[i].a)>0,"prism wall vanished or reversed");
    if (dmath) space(q,b.e,0,false);
    else free_at_shift(b.p,q,b.e);
    require(part_area(q,b.e)>0,"reversed prism outline");
    return Profile(q,b.e);
}
}

bool edit_profile9(const Ops& ops,Model& m) {
    if (ops.size()<2 || ops.size()>3 || ops.front().shape.compare(0,6,"prism_")!=0) return false;
    const auto& o=ops.back();
    if (o.kind!="delete_faces" && o.kind!="move_faces" && o.kind!="offset_faces") return false;
    Base b;
    if (!project(b,ops,1)) return false;
    require(!o.points.empty(),"no prism walls chosen");
    Profile p(b.p,b.e);
    if (ops.size()==3) {
        if (ops[1].kind!="fillet" || !ops[1].course.empty() || o.kind!="delete_faces") return false;
        remove_arcs(p,b,ops[1],o);
    } else {
        space(b.p,b.e,0,false);
        p=modify_walls(b,p,o);
    }
    hull(m,p,0,b.z,b.h);
    m.face(times(loop(p.slice(0,b.z))));
    m.face(loop(p.slice(0,b.z+b.h)));
    m.area=m.area+2*p.sizes(0).area(0);
    return true;
}

bool prism9(const Ops& ops,Model& m) {
    if (ops.size()<2) return false;
    if (sheet(m,ops) || rounded_pocket(m,ops)) return true;
    auto& o=ops.back();
    const auto n=ops.size()-1;
    const bool open=o.kind=="shell",round=o.kind=="fillet",do_draft=o.kind=="draft";
    if (!(open || round || do_draft || o.kind=="offset")) return false;
    Base b;
    if (!project(b,ops,n)) return false;
    Profile p(b.p,b.e);
    bool boxes=ops.front().shape=="box";
    if (!boxes && round) return false;
    if (do_draft) {
        if (!boxes) prism_draft(m,b,p,o);
        else if (n==2) draft(m,b,o);
        else return false;
        return true;
    }
    const R d=abs(o.d);
    if (d==0) return false;
    if (round) {
        if (!b.hole.empty() || !o.course.empty() || !convex_edges(b,p,o)) return false;
        space(b.p,b.e,d,true);
        offset(m,kernel_profile(p,d),b.z+d,b.h-2*d,d,false);
        return true;
    }
    if (!boxes && o.cut) {
        if (std::all_of(p.h.begin(),p.h.end(),[](auto& f){return f.q>0;})) return false;
        Path v;
        for (auto& f:p.h) v.push_back(f.m);
        space(b.p,b.e,margin_miter(v,d),false);
    } else space(b.p,b.e,d,boxes);
    if (open) {
        if (!b.hole.empty()) return false;
        if (boxes && step_wall(m,b,p,o)) return true;
        if (o.side!="inside" || !open_top(b,o)) return false;
        tray(m,b,p,o);
        return true;
    }
    if (b.hole.empty()) offset(m,p,b.z,b.h,o.d,o.cut);
    else {
        if (n!=2 || b.p.size()!=4 || b.hole.size()!=4) return false;
        space(b.hole,b.e,d,true);
        Profile hole(b.hole,b.e);
        offset(m,p,b.z,b.h,o.d,o.cut,&hole,b.floor_slab);
    }
    return true;
}
}
