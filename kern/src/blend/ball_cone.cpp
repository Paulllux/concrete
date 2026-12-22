// The round of a ball that rolls along a straight edge between two planes while its radius grows linearly:
//
//   ["fillet", choice, {"variation": [[point, radius], [point, radius]], "section": "ball"}]
//
// The two points lie on the line of the edge; the radius belongs to the ball whose contacts lie in the plane through the point
// across the edge. (Without "section" the sections across the edge are arcs of those radii: another surface.)
//
// All these balls are copies of one ball scaled about the point A of the line where the radius is 0. Their centers run along
// a line through A, so their envelope is a cone of revolution about that line with its apex in A (G. Lukacs 1998, Differential
// geometry of G1 variable radius rolling ball blend surfaces, CAGD 15(6); M. Peternell and H. Pottmann 1997, Computing rational
// parametrizations of canal surfaces, J. Symbolic Computation 23: a canal surface with linear center and radius is a cone).
// With e the unit direction of growing radius, k the growth per length, n1 and n2 the outward normals and m = (n1 + n2) / (1 + n1.n2),
// the center for the point A + s e is A + s (e - k m) and the ball touches plane i at A + s (e - k m + k n_i): a line through A.
// Along a concave edge the ball lies outside, and k changes sign there.
//
// The round ends on the faces at the ends of the edge: a sphere about A in an arc of a circle, a plane in a conic: a central
// projection of that arc from A, so again a rational quadratic (Piegl and Tiller, The NURBS Book, 1997, section 7.3).
//
// Between the edge, the two planes and the cone nothing else of the body may lie. That part lies in a wedge from A: between both
// planes and the plane through the two contact lines. A plane through A whose normal is a sum of those three outward ones, with
// weights >= 0, keeps the whole wedge on one side, and every plane through A that does so is one of these (Farkas). So an edge or
// a face is out of the way when such weights exist with its control points strictly on the other side (convex hull property). Every
// point of a plane, cylinder or cone lies between two points of its edges or the apex; of a sphere or torus the center and radius
// count. On the two planes and the faces at the ends only the edges matter, each by itself.
#include "blend/rolling_ball.h"
#include "breuk.h"
#include "filter.h"
#include "core/libm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <utility>
#include <vector>

namespace wkern::rolling_ball {
namespace {
using algebra::Fraction;
using algebra::filter::binary;

P unit(P a) { const double l=norm(a); require(l>0,"fillet: zero direction"); return a/l; }

struct Course { P apex,e; double k=0; };
// The line of centers from two points with their radii; the apex as a rounded fraction, so that A is the point meant by the
// input when that is a point in doubles.
Course line_of_centers(P p,double r,P q,double s) {
    require(r>=0 && s>=0 && r!=s,"fillet: two different radii expected for a growing ball");
    const Fraction f=binary(r)/(binary(s)-binary(r));
    auto back=[&](double a,double b) { return (binary(a)-(binary(b)-binary(a))*f).value(); };
    const double l=norm(q-p);
    require(l>0,"fillet: the two points of the variation coincide");
    return {{back(p.x,q.x),back(p.y,q.y),back(p.z,q.z)},(q-p)/(s>r?l:-l),std::abs(s-r)/l};
}

// Points against the wedge of three half spaces from the apex: per point its distances outside them.
struct Wedge {
    std::array<P,3> outward;
    P apex;
    double margin;
    std::vector<std::array<double,3>> points;
    void add(P p,double radius=0) {
        auto& g=points.emplace_back();
        for (std::size_t s=0;s<3;++s) g[s]=dot(outward[s],p-apex)-radius;
    }
    // Weights with all sums above the margin: the triangle of weights, cut off by every point.
    bool apart() const {
        std::vector<std::array<double,3>> w{{1,0,0},{0,1,0},{0,0,1}};
        for (auto& g:points) {
            auto value=[&](const std::array<double,3>& x) { return g[0]*x[0]+g[1]*x[1]+g[2]*x[2]-margin; };
            std::vector<std::array<double,3>> next;
            for (std::size_t i=0;i<w.size();++i) {
                const auto &a=w[i],&b=w[(i+1)%w.size()];
                const double u=value(a),v=value(b);
                if (u>0) next.push_back(a);
                if ((u>0)!=(v>0)) { const double t=u/(u-v); next.push_back({a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t}); }
            }
            w=std::move(next);
            if (w.empty()) return false;
        }
        std::array<double,3> middle{};
        for (auto& x:w) for (std::size_t s=0;s<3;++s) middle[s]+=x[s]/double(w.size());
        return std::all_of(points.begin(),points.end(),[&](auto& g) { return g[0]*middle[0]+g[1]*middle[1]+g[2]*middle[2]>margin/2; });
    }
};

// The surface a round ends on, seen from the apex: the distance along a direction.
struct End {
    const Surface& d;
    P apex;
    double size;
    End(const Surface& s,P a,double scale):d(s),apex(a),size(scale) {
        require(d.kind==Surface::plane || d.kind==Surface::sphere,"fillet: the growing ball runs into a face that is no plane or sphere");
        // The circle is then off by no more than this distance, far below the resolution of the hull.
        if (d.kind==Surface::sphere)
            require(norm(d.o-a)<=1e-13*scale,"fillet: the growing ball runs into a sphere that is not centered where its radius is zero");
    }
    double inverse(P q) const { // 1 / distance along q, linear in q for a plane
        return d.kind==Surface::sphere?1/d.r:dot(d.z,q)/dot(d.z,d.o-apex);
    }
};
}

Hull ball_fillet(const Hull& r0,const Choice& choice,const std::array<std::pair<P,double>,2>& law) {
    Hull r=r0;
    const double size=std::max(1.,r.size()),tol=1e-9*size;
    const Course c=line_of_centers(law[0].first,law[0].second,law[1].first,law[1].second);
    // The edge.
    int i=-1;
    for (int j=0;j<int(r.edges.size());++j) {
        const auto& e=r.edges[std::size_t(j)];
        const P a=r.points[std::size_t(e.a)],b=r.points[std::size_t(e.b)];
        const bool hit=choice.point?norm(e.k(closest(e.k,choice.low))-choice.low)<=1e-6*size
            :(norm(a-choice.low)<=1e-6*size && norm(b-choice.high)<=1e-6*size) || (norm(b-choice.low)<=1e-6*size && norm(a-choice.high)<=1e-6*size);
        if (!hit) continue;
        require(i<0,"fillet: more than one edge there for a growing ball");
        i=j;
    }
    require(i>=0,"fillet: no edge in the choice");
    const HullEdge edge=r.edges[std::size_t(i)];
    const std::array<int,2> v{edge.a,edge.b};
    const P a=r.points[std::size_t(v[0])],b=r.points[std::size_t(v[1])],T=unit(b-a);
    for (P p:edge.k.p) require(norm(cross(p-a,T))<=tol,"fillet: a growing ball needs a straight edge");
    for (auto& [p,x]:law) { (void)x; require(norm(cross(p-a,T))<=tol,"fillet: variation point not on the line of the edge"); }
    // The two faces along it, both planes; L has the edge from a to b.
    std::array<int,2> f{-1,-1};
    for (int j=0;j<int(r.faces.size());++j) for (auto& l:r.faces[std::size_t(j)].loops) for (int id:l) if (std::abs(id)==i+1) f[id>0?0:1]=j;
    require(f[0]>=0 && f[1]>=0 && f[0]!=f[1],"fillet: open hull");
    std::array<P,2> n;
    for (std::size_t s=0;s<2;++s) {
        const auto& g=r.faces[std::size_t(f[s])];
        require(g.d.kind==Surface::plane,"fillet: a growing ball rolls on two planes only");
        n[s]=g.d.z*(g.sense?1.:-1.);
    }
    const double turn=dot(n[1],cross(n[0],T)),k=turn<0?c.k:-c.k;
    require(std::abs(turn)>1e-9,"fillet: chosen edge between tangent faces");
    const P m=(n[0]+n[1])/(1+dot(n[0],n[1])),axis=c.e-m*k;
    const std::array<P,2> d{unit(axis+n[0]*k),unit(axis+n[1]*k)};
    const double sine=c.k/norm(axis),cosine=std::sqrt(1-sine*sine);
    const P z=axis/norm(axis);
    for (P p:{a,b}) require(dot(p-c.apex,c.e)>tol,"fillet: the radius of the ball becomes zero on the edge");

    // The arc of the cone at distance 1 from the apex: poles and weight; it is always shorter than half a circle, as
    // 1 + n1.n2 > 2 sine^2.
    const P u0=(d[0]-z*cosine)/sine,u1=(d[1]-z*cosine)/sine;
    const double w=norm(u0+u1)/2;
    require(w>1e-4,"fillet: arc of the growing ball too close to half a circle");
    const std::array<P,3> q{d[0],z*cosine+(u0+u1)*(sine/(2*w*w)),d[1]};
    const std::array<double,3> weight{1,w,1};

    P across=unit(cross(d[0],d[1]));
    if (dot(across,c.e)>0) across=across*-1.;
    const double outside=turn<0?1:-1;
    auto check=[&](const std::function<void(Wedge&)>& fill) {
        Wedge g{{n[0]*outside,n[1]*outside,across},c.apex,1e-12*size,{}};
        fill(g);
        require(g.apart(),"fillet: another part of the body in the way of the growing ball");
    };

    // Per end of the edge: the face it ends on, the edges that leave the vertex in both planes, cut at the contact lines.
    std::array<int,2> end{-1,-1};
    std::array<std::array<int,2>,2> contact; // points: end, side
    std::vector<char> cut(r.edges.size(),0);
    std::array<std::array<double,3>,2> inverse;
    for (std::size_t j=0;j<2;++j) {
        std::array<int,2> next{-1,-1};
        int degree=0;
        for (int x=0;x<int(r.edges.size());++x) {
            const auto& e=r.edges[std::size_t(x)];
            degree+=(e.a==v[j])+(e.b==v[j]);
            if (x!=i && (e.a==v[j] || e.b==v[j])) for (std::size_t s=0;s<2;++s)
                for (auto& l:r.faces[std::size_t(f[s])].loops) for (int id:l) if (std::abs(id)==x+1) next[s]=x;
        }
        require(degree==3 && next[0]>=0 && next[1]>=0 && next[0]!=next[1],"fillet: more than three edges at the end of a growing ball");
        for (int g=0;g<int(r.faces.size());++g) if (g!=f[0] && g!=f[1])
            for (auto& l:r.faces[std::size_t(g)].loops) for (int id:l) if (std::abs(id)==next[0]+1) end[j]=g;
        require(end[j]>=0,"fillet: open hull");
        const End on(r.faces[std::size_t(end[j])].d,c.apex,size);
        for (std::size_t p=0;p<3;++p) {
            inverse[j][p]=on.inverse(q[p]);
            require(inverse[j][p]*size>1e-9,"fillet: the growing ball misses the face at the end of its edge");
        }
        for (std::size_t s=0;s<2;++s) {
            auto& e=r.edges[std::size_t(next[s])];
            const P p=c.apex+d[s]/inverse[j][2*s];
            const double t=closest(e.k,p);
            require(norm(e.k(t)-p)<=tol && t>1e-9 && t<1-1e-9,"fillet: the growing ball runs past the edge of a face");
            const bool forward=e.a==v[j]; // away from the vertex
            e.k=forward?sub_edge(e.k,t,1):sub_edge(e.k,0,t);
            (forward?e.k.p.front():e.k.p.back())=p;
            check([&](Wedge& g) { for (std::size_t x=0;x<e.k.p.size();++x) if (x!=(forward?0:e.k.p.size()-1)) g.add(e.k.p[x]); });
            contact[j][s]=(forward?e.a:e.b)=int(r.points.size());
            r.points.push_back(p);
            cut[std::size_t(next[s])]=1;
        }
    }
    const std::size_t low=dot(b-a,c.e)>0?0:1; // the end nearer to the apex
    for (std::size_t p=0;p<3;++p) require(inverse[low][p]>inverse[1-low][p],"fillet: the faces at both ends of the growing ball meet");
    for (int j=0;j<int(r.faces.size());++j) {
        const auto& face=r.faces[std::size_t(j)];
        if (j==f[0] || j==f[1] || j==end[0] || j==end[1]) {
            for (auto& l:face.loops) for (int id:l) if (const auto x=std::size_t(std::abs(id)-1);int(x)!=i && !cut[x])
                check([&](Wedge& g) { for (P p:r.edges[x].k.p) g.add(p); });
            continue;
        }
        check([&](Wedge& g) {
            const auto& s=face.d;
            if (s.kind==Surface::sphere || s.kind==Surface::torus) { g.add(s.o,s.r+std::abs(s.R)); return; }
            for (auto& l:face.loops) for (int id:l) for (P p:r.edges[std::size_t(std::abs(id)-1)].k.p) g.add(p);
            if (s.kind==Surface::cone) g.add(s.o-s.z*(s.r/dmath::tan(s.angle)));
            if (s.kind==Surface::spline) for (auto& row:s.patch.p) for (P p:row) g.add(p);
        });
    }

    // The new edges: both contact lines from a to b, and the two arcs around the new face.
    auto add=[&](int from,int to,const Curve& curve) { r.edges.push_back({from,to,curve}); return int(r.edges.size()); };
    auto straight=[&](std::size_t s) {
        const int from=contact[0][s],to=contact[1][s];
        return add(from,to,nurbs::line(r.points[std::size_t(from)],r.points[std::size_t(to)]));
    };
    const int left=straight(0),right=straight(1);
    auto arc=[&](std::size_t j,bool back) { // from L to R, or back
        std::array<P,3> p;
        std::array<double,3> W;
        for (std::size_t x=0;x<3;++x) { W[x]=weight[x]*inverse[j][x]; p[x]=c.apex+q[x]/inverse[j][x]; }
        p[0]=r.points[std::size_t(contact[j][0])]; p[2]=r.points[std::size_t(contact[j][1])];
        Curve curve=nurbs::bezier({p[0],p[1],p[2]},{1,W[1]/std::sqrt(W[0]*W[2]),1});
        return back?add(contact[j][1],contact[j][0],nurbs::times(curve)):add(contact[j][0],contact[j][1],curve);
    };
    const std::array<int,2> ends{arc(0,false),arc(1,true)};
    for (std::size_t s=0;s<2;++s) for (auto& l:r.faces[std::size_t(f[s])].loops) for (int& id:l)
        if (std::abs(id)==i+1) id=id>0?left:-right;
    for (std::size_t j=0;j<2;++j) for (auto& l:r.faces[std::size_t(end[j])].loops) for (std::size_t x=0;x<l.size();++x) {
        const auto& e=r.edges[std::size_t(std::abs(l[x])-1)];
        if ((l[x]>0?e.b:e.a)!=contact[j][j?0:1]) continue; // where the loop reached the old vertex
        l.insert(l.begin()+std::ptrdiff_t(x)+1,-ends[j]);
        break;
    }
    Face face;
    face.d.kind=Surface::cone;
    face.d.angle=dmath::asin(sine);
    face.d.z=z;
    const double mid=1/(inverse[0][1]+inverse[1][1]); // a point of the axis between the ends
    face.d.o=c.apex+z*(2*mid*cosine);
    face.d.r=2*mid*sine;
    face.d.x=unit(u0);
    face.sense=turn<0;
    face.loops={{-left,ends[0],right,ends[1]}};
    r.touch.push_back({r.faces[std::size_t(f[0])].d,face.d});
    r.touch.push_back({r.faces[std::size_t(f[1])].d,face.d});
    r.faces.push_back(face);
    Hull out=sew(pieces(r)); // without the points and the edge that are gone
    out.deviation=r.deviation; out.parts=r.parts;
    inherit_touch(out,r);
    return out;
}
}
