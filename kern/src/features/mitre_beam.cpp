// Beam along a polygonal path with miters: check for self-intersection, and sizes.
#include "features/profile_sweep.h"

namespace wkern::sweep {
using namespace feat;
namespace {
using feat::Loop;
using Row = std::vector<P>;
using Index = std::size_t;


// Widen the bounding boxes of the center lines by d on both sides. For a planar path the distance in projection
// onto xy is enough, because the z intervals always overlap. The miter separates neighbors.
void gap(const Row& path, bool is_closed, const R& d) {
    const Index n=path.size()-1;
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (is_closed && !i && j+1==n) continue;
        bool freeform=false;
        for (int k=0;k<3 && !freeform;++k) {
            auto separate=[&](Index a, Index b) {
                return std::max(path[a][k],path[a+1][k])+2*d < std::min(path[b][k],path[b+1][k]);
            };
            freeform=separate(i,j) || separate(j,i);
        }
        require(freeform,"no proven room between non-adjacent branches");
    }
}

// Simple loops in the yz plane. The determinant also decides on which side a horizontal ray crosses an edge.
R det(const P& a, const P& b) { return a[1]*b[2]-a[2]*b[1]; }
int flank(const P& a, const P& b, const P& c) { return sign(det(b-a,c-a)); }
bool touches(const P& a, const P& b, const P& c, const P& d) {
    for (int k : {1,2})
        if (std::max(a[k],b[k])<std::min(c[k],d[k]) || std::max(c[k],d[k])<std::min(a[k],b[k]))
            return false;
    return flank(a,b,c)*flank(a,b,d)<=0 && flank(c,d,a)*flank(c,d,b)<=0;
}
bool inner(const Row& p, const P& q) {
    bool in=false;
    for (Index i=0;i<p.size();++i) {
        auto &a=p[i], &b=p[(i+1)%p.size()];
        if ((a[2]>q[2])!=(b[2]>q[2]) && flank(a,b,q)==sign(b[2]-a[2])) in=!in;
    }
    return in;
}
void check_loop(const Row& p, const std::vector<Row>& earlier) {
    const Index n=p.size();
    for (Index i=0;i<n;++i) {
        auto &a=p[i], &b=p[(i+1)%n];
        require(flank(a,b,p[(i+2)%n])!=0,"degenerate corner in sweep profile");
        for (Index j=i+2;j<n;++j)
            if (i || j+1<n) require(!touches(a,b,p[j],p[(j+1)%n]),"self-intersecting sweep profile");
        for (auto& q : earlier) for (Index j=0;j<q.size();++j)
            require(!touches(a,b,q[j],q[(j+1)%q.size()]),"touching loops in sweep profile");
    }
    for (Index i=0;i<earlier.size();++i)
        require(!i ? inner(earlier[i],p[0]) : !inner(earlier[i],p[0]) && !inner(p,earlier[i][0]),
            "hole outside the profile or nested holes");
}

void beam(const Recipe& o, const Row& u, const std::vector<R>& length, Model& m) {
    const auto& p=o.path;
    const Index n=u.size();
    const bool is_closed=p.front()==p.back();
    require(o.angle=="verstek" && u.front()==axis(0),"polygon requires miter and start direction +x");
    // y points to the left relative to the direction of travel. A corner α shortens both its branches by y
    // sin(α)/(1+cos(α)).
    std::vector<R> t(n+1);
    R largest;
    for (Index i=0;i<n;++i) {
        require(u[i][2]==0,"miter of polygon outside a horizontal path");
        if (!i && !is_closed) continue;
        auto& v=u[(i+n-1)%n];
        R divisor=1+dot(v,u[i]);
        require(divisor>0,"reversal on miter path");
        t[i]=cross(v,u[i])[2]/divisor;
        if (abs(t[i])>largest) largest=abs(t[i]);
    }
    if (is_closed) t[n]=t[0];
    std::vector<Row> profile;
    R surface_area, moment, range;
    for (auto& loop : o.profile) {
        require(loop.radius==0 && loop.points.size()>=3,"polygon expected as sweep profile");
        Row q;
        for (auto& point : loop.points) {
            P a=point-p[0];
            require(a[0]==0,"profile not in the start plane");
            if (abs(a[1])>range) range=abs(a[1]);
            q.push_back(a);
        }
        check_loop(q,profile);
        // Signed triangles (0,a,b), centroid (a+b)/3.
        R A,M;
        for (Index j=0;j<q.size();++j) {
            auto &a=q[j], &b=q[(j+1)%q.size()];
            R part=det(a,b)/2;
            A=A+part;
            M=M+part*(a[1]+b[1])/3;
        }
        require(A!=0,"loop without area in sweep profile");
        if ((A>0)!=profile.empty()) {
            std::reverse(q.begin(),q.end());
            A=-A; M=-M;
        }
        surface_area=surface_area+A;
        moment=moment+M;
        profile.push_back(std::move(q));
    }
    // The farthest vertex lies across at |y|, lengthwise at most |t y| past the end of the center line.
    gap(p,is_closed,range*root(1+largest*largest));
    std::vector<Loop> begin,end;
    for (Index i=0;i<n;++i) {
        R k=t[i]+t[i+1];
        m.volume=m.volume+surface_area*length[i]-moment*k;
        for (auto& q : profile) {
            Row a,b;
            for (auto& point : q) {
                const R& y=point[1];
                // The available length is affine and reaches its minimum at at least one vertex.
                require(length[i]>k*y,"miter planes cross in the profile");
                P transverse=cross(axis(2),u[i])*y+axis(2)*point[2];
                a.push_back(p[i]+transverse+u[i]*(y*t[i]));
                b.push_back(p[i+1]+transverse-u[i]*(y*t[i+1]));
            }
            for (Index j=0;j<q.size();++j) {
                Index h=(j+1)%q.size();
                m.face({a[j],a[h],b[h],b[j]});
                m.area=m.area+norm(q[h]-q[j])*(length[i]-k*(q[j][1]+q[h][1])/2);
            }
            if (!is_closed && i==0) begin.push_back(times(polygon(a)));
            if (!is_closed && i+1==n) end.push_back(polygon(b));
        }
    }
    if (!is_closed) {
        m.face(begin.front(),{begin.begin()+1,begin.end()});
        m.face(end.front(),{end.begin()+1,end.end()});
        m.area=m.area+2*surface_area;
    }
}

// The four rulings per branch run through the main axes of the two ellipses. At a round corner only the inner
// half ends on the ellipse. The outer halves touch two octants of the same sphere.
void tube(const Recipe& o, const Row& u, const std::vector<R>& length, Model& m) {
    auto& p=o.path;
    auto& loop=o.profile.front();
    const R r=loop.radius;
    const Index n=u.size();
    const bool round=o.angle=="rond";
    require(o.profile.size()==1 && r>0 && loop.points.size()==1 && loop.points.front()==p.front(),
        "centered circular disk required");
    require((round ? n==2 : o.angle=="verstek") && p.front()!=p.back(),"open tube with miter or one round corner expected");
    R L;
    for (Index i=0;i<n;++i) {
        if (i) require(dot(u[i-1],u[i])==0,"right angle required for tube");
        require(length[i]>(int(i>0)+int(i+1<n))*r,"branch too short for tube");
        L=L+length[i];
    }
    gap(p,false,r*root(2));
    // The first moments of the disk and of its outline are zero.
    m.volume=pi()*r*r*L;
    m.area=2*pi()*r*(L+r);
    if (round) {
        // At height z the overlap is a square of side sqrt(r²-z²). Per cylinder int r cos(t) r dt = 2 r²
        // vanishes on the inside.
        m.volume=m.volume+(pi()-4)*r*r*r/3;
        m.area=m.area+(pi()-4)*r*r;
    }
    const P w=cross(u[0],u[1]);
    std::array<P,4> normal{u[1],w,-u[1],-w};
    Loop a;
    for (auto& v : normal) a.push_back(arc(p[0]+v*r,p[0]));
    m.face(times(a));
    for (Index i=0;i<n;++i) {
        Loop b;
        auto& c=p[i+1];
        for (int j=0;j<4;++j) {
            auto& v=normal[j];
            if (i+1==n) {
                b.push_back(arc(c+v*r,c));
                continue;
            }
            R h=dot(v,u[i+1]);
            require(h==0 || abs(h)==1,"main axes of miter ellipses offset");
            P point=c+(v-u[i]*h)*r;
            if (round && j==2) point=c+v*r;
            b.push_back(round && (j==1 || j==2) ? arc(point,c) : ellipse(point,c));
            // The same ellipse point projected onto the new transverse plane.
            v=v-(u[i]+u[i+1])*h;
        }
        for (int j=0;j<4;++j) {
            int k=(j+1)%4;
            LoopEdge back=b[j];
            back.p=b[k].p;
            m.cylinder({a[j],a[k].p,back,b[j].p},p[i],u[i],r);
        }
        if (round && i==0) {
            P outer=c+normal[2]*r;
            m.sphere({arc(b[1].p,c),b[2],arc(outer,c)},c,r);
            m.sphere({arc(b[3].p,c),arc(outer,c),b[2]},c,r);
            b[2].p=outer;
        }
        a=std::move(b);
    }
    m.face(a);
}
}

void polygon_path(const Recipe& o, Model& m) {
    require(o.path.size()>=3 && !o.profile.empty(),"incomplete polygon path or no profile");
    Row u;
    std::vector<R> length;
    for (Index i=1;i<o.path.size();++i) {
        P v=o.path[i]-o.path[i-1];
        R l=norm(v);
        require(l>0,"zero branch on polygon path");
        u.push_back(v/l);
        length.push_back(l);
    }
    if (o.profile.front().radius==0) beam(o,u,length,m);
    else tube(o,u,length,m);
}
}
