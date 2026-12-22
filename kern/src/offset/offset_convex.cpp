// Offset of a convex solid (route "rond"): the solid grown by d > 0, the set of all points within d of it (Minkowski
// sum with a ball), as a B-rep with exact surfaces.
//
// A solid is convex here if every edge is convex (the two faces make an angle below 180 degrees to the outside) or
// tangent (both faces have the same normal along the whole edge), and every face is convex outward. Then no part of
// the offset cuts off another and its structure follows from that of the solid:
//
// - every face shifts by d along its outward normal to the parallel surface: a plane stays a plane, a sphere a sphere
//   about the same center (radius r + d), a cylinder, cone or torus the same kind about the same axis (a torus: tube
//   radius r + d, a spindle torus too);
// - its edges shift along: q -> q + d n(q). A circle that maps onto a circle (a sphere scales about its center, a
//   meridian or parallel of a surface of revolution stays one) becomes exactly a circle; otherwise a B-spline within
//   1e-10 of the size (the error counts in the deviation);
// - a convex edge becomes a tube of radius d around the edge: a torus around a circular arc, a cylinder around a line;
//   its end edges are meridians in the plane perpendicular to the edge;
// - a vertex where the normal jumps becomes a piece of the sphere of radius d about that point: bounded by the end
//   edges of the tubes and, where a face has an apex there (the tip of a cone or of a spindle torus), by the shifted
//   apex: a circle about the axis of that face.
//
// A concave edge (offset with cutting and trimming), a partly tangent edge or a B-spline face: refused with the
// reason.
#include "offset/offset.h"
#include "core/types.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using rolling_ball::Hull;
using rolling_ball::Piece;
using rolling_ball::Surface;
using Curve=nurbs::Curve;
using free11::norm;
using free11::dot;
using free11::cross;
using P=free11::P;

P one(P a) { double l=norm(a); require(l>0,"offset: zero direction"); return a/l; }
using RollingBall_Face=rolling_ball::Face;

struct Sphere {
    const Hull& r;
    const double d;
    double size=1;
    std::vector<std::array<int,2>> faces_of; // per edge: face that follows it (+), face against it (-)
    std::vector<char> kind;                    // per edge: 'r' tangent, 'b' convex
    std::vector<std::array<Curve,2>> shifted;
    double deviation=0;

    Sphere(const Hull& hull,double distance):r(hull),d(distance) {
        for (auto& p:r.points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    }

    // Outward normal of face f in q; the hint chooses the direction on an axis (the apex of a face).
    P normal(int f,P q,P hint) const {
        const auto& v=r.faces[f];
        P n;
        v.d.foot(q,n,hint);
        return v.sense?n:n*-1.;
    }
    P translate(int f,P q,P hint) const { return q+normal(f,q,hint)*d; }

    static bool circle(const Curve& k,P& c,P& n) {
        if (k.g!=2) return false;
        P a=k(0),m=k(.5),b=k(1);
        P u=m-a,w=b-a;
        if (norm(w)<1e-12*(1+norm(a))) { w=k(.25)-a; u=k(.75)-a; }
        double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
        if (!(std::abs(det)>1e-24*uu*ww)) return false;
        double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
        c=a+u*al+w*be;
        double R=norm(a-c);
        for (int i=1;i<16;++i) if (std::abs(norm(k(i/16.)-c)-R)>1e-9*(1+R)) return false;
        P x=cross(a-c,m-c);
        if (!(norm(x)>1e-12*R*R)) x=cross(a-c,k(.25)-c);
        n=one(x);
        return true;
    }
    // Circle through three points.
    static bool circle3(P a,P b,P q,P& c,P& n,double& R) {
        P u=b-a,w=q-a;
        double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
        if (!(std::abs(det)>1e-24*uu*ww)) return false;
        double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
        c=a+u*al+w*be;
        R=norm(a-c);
        n=one(cross(u,w));
        return true;
    }

    // The curve k on face f, shifted: exactly a circle or line if the image is one, otherwise fitted.
    Curve translate_curve(int f,const Curve& k) {
        const double eps=1e-6;
        auto image=[&](double t) {
            P hint=t<=0?k(eps):t>=1?k(1-eps):k(t);
            return translate(f,k(t),hint);
        };
        const P A=image(0),B=image(1);
        const double tol=1e-11*size;
        P c,n;
        if (circle(k,c,n)) {
            const bool is_closed=norm(k(0)-k(1))<1e-12*size;
            P q1=image(is_closed?.25:.5),q2=image(is_closed?.5:.75);
            P cc,nn; double R;
            if (circle3(A,q1,q2,cc,nn,R)) {
                bool good=true;
                for (int i=1;i<32 && good;++i) {
                    P q=image(i/32.);
                    good=std::abs(norm(q-cc)-R)<=tol && std::abs(dot(q-cc,nn))<=tol;
                }
                if (good) {
                    // Counter-clockwise from A to B through the middle image.
                    P mid=image(.5);
                    P z=cross(A-cc,mid-cc);
                    if (is_closed || norm(z)<1e-9*R*R) z=cross(A-cc,image(.25)-cc);
                    return rolling_ball::arc(cc,one(z),A,is_closed?A:B);
                }
            }
        }
        if (k.g==1 && k.p.size()==2) {
            bool good=true;
            for (int i=1;i<16 && good;++i) {
                P q=image(i/16.),e=B-A;
                good=norm(cross(q-A,e))<=tol*norm(e);
            }
            if (good) return nurbs::line(A,B);
        }
        const double bound=1e-10*size;
        auto pv=rolling_ball::fit_degree([&](double t) { P p=image(t); return std::vector<double>{p.x,p.y,p.z}; },
                                  [](const std::vector<double>& a,const std::vector<double>& b) {
                                      return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]});
                                  },bound,7,2,512);
        if (!(pv.error<=bound)) throw Unsupported("offset: shifted edge not approximated within the bound");
        deviation=std::max(deviation,pv.error);
        Curve out;
        out.g=pv.g; out.k=pv.knots;
        for (auto& v:pv.poles) out.p.push_back({v[0],v[1],v[2]});
        out.w.assign(out.p.size(),1.);
        out.p.front()=A; out.p.back()=B;
        return out;
    }

    Surface parallel(const RollingBall_Face& v) const;

    Hull make();
};

Surface Sphere::parallel(const RollingBall_Face& v) const {
    Surface x=v.d;
    const double s=v.sense?d:-d;
    switch (x.kind) {
    case Surface::plane: x.o=x.o+one(x.z)*s; break;
    case Surface::sphere: case Surface::cylinder: case Surface::torus:
        x.r+=s;
        require(x.r>0,"offset: a concave round face vanishes (radius smaller than the distance)");
        break;
    case Surface::cone: x.r+=s/dmath::cos(x.angle); break;
    case Surface::spline: throw Unsupported("offset of a convex solid: B-spline face not supported yet");
    }
    return x;
}

// A corner: face f in loop l at position i, between edge in (ends in the vertex) and edge out.
struct Angle { int face,loop,place,in,out,point; };

Hull Sphere::make() {
    const int nr=int(r.edges.size());
    faces_of.assign(nr,{-1,-1});
    for (int f=0;f<int(r.faces.size());++f) for (auto& l:r.faces[f].loops) for (int id:l) {
        auto& z=faces_of.at(std::abs(id)-1)[id>0?0:1];
        require(z<0,"offset: edge used twice in the same direction");
        z=f;
    }
    for (auto& z:faces_of) require(z[0]>=0 && z[1]>=0,"offset: open shell");
    // Kind of every edge from the normals along its interior.
    kind.assign(nr,'r');
    for (int i=0;i<nr;++i) {
        const auto& k=r.edges[i].k;
        int touch=0,sphere=0;
        for (int j=1;j<16;++j) {
            double t=j/16.;
            auto [p,tv]=k.touch(t);
            P n1=normal(faces_of[i][0],p,p),n2=normal(faces_of[i][1],p,p);
            P x=cross(n1,n2);
            if (norm(x)<1e-7) ++touch;
            else if (dot(x,tv)>0) ++sphere;
            else throw Unsupported("offset: concave edge; the offset without trimming requires a convex solid");
        }
        require(touch==15 || sphere==15,"offset: edge partly tangent and partly convex");
        kind[i]=touch==15?'r':'b';
    }
    for (auto& v:r.faces) parallel(v);
    // Shifted edges per side; a tangent edge has one shifted edge.
    shifted.resize(nr);
    for (int i=0;i<nr;++i) {
        shifted[i][0]=translate_curve(faces_of[i][0],r.edges[i].k);
        shifted[i][1]=kind[i]=='r'?shifted[i][0]:translate_curve(faces_of[i][1],r.edges[i].k);
    }
    auto edge_of=[&](int id,int f)->Curve {
        // The shifted edge as face f uses it (signed id).
        const int i=std::abs(id)-1;
        const int flank=faces_of[i][0]==f && id>0?0:1;
        return id>0?shifted[i][flank]:nurbs::times(shifted[i][flank]);
    };
    // Corners and the fan around every vertex.
    std::vector<Angle> angles;
    std::map<int,int> in_to_angle;
    for (int f=0;f<int(r.faces.size());++f) {
        const auto& ls=r.faces[f].loops;
        for (int l=0;l<int(ls.size());++l) for (int q=0;q<int(ls[l].size());++q) {
            int a=ls[l][q],b=ls[l][(q+1)%ls[l].size()];
            const auto& e=r.edges[std::abs(a)-1];
            int v=a>0?e.b:e.a;
            in_to_angle[a]=int(angles.size());
            angles.push_back({f,l,q,a,b,v});
        }
    }
    auto at=[&](int id,bool end) {
        // A point of edge id (signed) close to its end or start, as hint for the normal.
        const auto& k=r.edges[std::abs(id)-1].k;
        const bool curve_end=(id>0)==end;
        return k(curve_end?1-1e-6:1e-6);
    };
    // Per corner: normal along the incoming and the outgoing edge, and whether the face has an apex there.
    struct Normals { P in,out; bool top; };
    std::vector<Normals> nh(angles.size());
    for (std::size_t h=0;h<angles.size();++h) {
        const auto& c=angles[h];
        P v=r.points[c.point];
        nh[h].in=normal(c.face,v,at(c.in,true));
        nh[h].out=normal(c.face,v,at(c.out,false));
        nh[h].top=norm(nh[h].in-nh[h].out)>1e-9;
        if (nh[h].top) {
            const auto s=r.faces[c.face].d.kind;
            require(s==Surface::cone || s==Surface::torus,"offset: kink in the normal inside a face");
        }
    }
    // The shifted apex of face f in corner h: a circle about the axis of the face, from P_in to P_out, with the face
    // on the left (the meridian of the incoming edge is perpendicular to it).
    std::vector<Curve> top_arc(angles.size());
    for (std::size_t h=0;h<angles.size();++h) if (nh[h].top) {
        const auto& c=angles[h];
        const auto& dr=r.faces[c.face].d;
        P v=r.points[c.point];
        P a=v+nh[h].in*d,b=v+nh[h].out*d;
        P z=one(dr.z);
        P m=dr.o+z*dot(a-dr.o,z);
        require(norm(a-m)>1e-9*size,"offset: apex on the axis of the normal");
        P tau=one(cross(z,a-m));
        Curve kin=edge_of(c.in,c.face);
        auto [pe,te]=kin.touch(1.);
        P left=cross(nh[h].in,tau);
        if (dot(left,te*-1.)<0) z=z*-1.;
        top_arc[h]=rolling_ball::arc(m,z,a,b);
    }
    // End arc of a tube at vertex v, from v + d n1 to v + d n2 (shorter than a semicircle).
    auto end_arc=[&](P v,P n1,P n2) {
        P a=v+n1*d,b=v+n2*d;
        return rolling_ball::arc(v,one(cross(n1,n2)),a,b);
    };
    std::vector<Piece> out;
    // Shifted faces.
    for (int f=0;f<int(r.faces.size());++f) {
        const auto& v=r.faces[f];
        Piece s{parallel(v),v.sense,{}};
        for (int l=0;l<int(v.loops.size());++l) {
            auto& loop=s.loops.emplace_back();
            for (int q=0;q<int(v.loops[l].size());++q) {
                int id=v.loops[l][q];
                loop.push_back(edge_of(id,f));
                const int h=in_to_angle.at(id);
                if (nh[h].top) loop.push_back(top_arc[h]);
            }
        }
        out.push_back(std::move(s));
    }
    // Tubes around the convex edges.
    for (int i=0;i<nr;++i) if (kind[i]=='b') {
        const auto& e=r.edges[i];
        P c,n;
        Surface tube;
        if (circle(e.k,c,n)) {
            double R=norm(e.k(0)-c);
            require(R>d,"offset: tube around an edge with a radius of curvature smaller than the distance");
            tube.kind=Surface::torus; tube.o=c; tube.z=n; tube.x=one(e.k(0)-c); tube.R=R; tube.r=d;
        } else if (e.k.g==1 && e.k.p.size()==2) {
            tube.kind=Surface::cylinder; tube.o=e.k(0); tube.z=one(e.k(1)-e.k(0)); tube.r=d;
            P x=cross(tube.z,P{1,0,0});
            if (norm(x)<.5) x=cross(tube.z,P{0,1,0});
            tube.x=one(x);
        } else throw Unsupported("offset: tube around a free edge not supported yet");
        const int f1=faces_of[i][0],f2=faces_of[i][1];
        P a=r.points[e.a],b=r.points[e.b];
        P a1=normal(f1,a,e.k(1e-6)),a2=normal(f2,a,e.k(1e-6));
        P b1=normal(f1,b,e.k(1-1e-6)),b2=normal(f2,b,e.k(1-1e-6));
        Piece s{tube,true,{}};
        s.loops.push_back({nurbs::times(shifted[i][0]),end_arc(a,a1,a2),shifted[i][1],end_arc(b,b2,b1)});
        out.push_back(std::move(s));
    }
    // Sphere pieces around the vertices where the normal jumps: the fan clockwise seen from outside.
    std::vector<char> handled(angles.size(),0);
    for (std::size_t h0=0;h0<angles.size();++h0) if (!handled[h0]) {
        std::vector<Curve> row;
        P sum{};
        std::size_t h=h0;
        int steps=0;
        do {
            handled[h]=1;
            const auto& c=angles[h];
            P v=r.points[c.point];
            sum=sum+nh[h].in+nh[h].out;
            if (nh[h].top) row.push_back(top_arc[h]);
            auto it=in_to_angle.find(-c.out);
            require(it!=in_to_angle.end(),"offset: no neighbor across an edge");
            const std::size_t g=std::size_t(it->second);
            require(angles[g].point==c.point,"offset: fan around a vertex not closed");
            if (kind[std::abs(c.out)-1]=='b') row.push_back(end_arc(v,nh[h].out,nh[g].in));
            h=g;
            require(++steps<=int(angles.size()),"offset: fan around a vertex does not go round");
        } while (h!=h0);
        if (row.empty()) continue;
        // A vertex in a smooth chain of convex edges (a seam of a cone or cylinder face crossing a circular edge): the
        // normals around the point take only two values, the tubes join there without a kink and a sphere piece would
        // have no area. Then no sphere piece.
        {
            std::vector<P> normals;
            std::size_t g=h0;
            do {
                for (P x:{nh[g].in,nh[g].out}) {
                    bool created=true;
                    for (P y:normals) created=created && !(x.x==y.x && x.y==y.y && x.z==y.z);
                    if (created) normals.push_back(x);
                }
                g=std::size_t(in_to_angle.find(-angles[g].out)->second);
            } while (g!=h0);
            bool top=false;
            g=h0;
            do { top=top || nh[g].top; g=std::size_t(in_to_angle.find(-angles[g].out)->second); } while (g!=h0);
            if (normals.size()<=2 && !top) continue;
        }
        // Counter-clockwise from outside: reversed order, every arc reversed.
        std::reverse(row.begin(),row.end());
        for (auto& k:row) k=nurbs::times(k);
        Surface sphere;
        sphere.kind=Surface::sphere; sphere.o=r.points[angles[h0].point]; sphere.r=d;
        // Check the direction: the loop turns counter-clockwise about the mean normal.
        P area{};
        P m=one(sum);
        P previous=row.front()(0);
        for (auto& k:row) for (int j=1;j<=8;++j) {
            P q=k(j/8.);
            area=area+cross(previous-sphere.o,q-sphere.o);
            previous=q;
        }
        require(dot(area,m)>0,"offset: sphere piece around a vertex wrongly oriented");
        // Poles outside the piece: the equator through the middle of the fan.
        sphere.x=m;
        P z=cross(m,P{0,0,1});
        if (norm(z)<.5) z=cross(m,P{1,0,0});
        sphere.z=one(z);
        // A sphere piece spanning more than 169 degrees along the meridians (a sharp corner: the fan of normals
        // reaches almost 90 degrees from m or more) does not fit one rational piece per direction. It then becomes a
        // fan of sectors from m (which lies inside the convex piece: m is a sum of its corner directions), one per
        // edge: the edge and two spokes (great circles) to m. Every sector gets its own placement of the sphere: the
        // equator through its edge, the poles on either side, so that the sector stays within 90 degrees of the
        // equator (the spokes are great circles shorter than 90 degrees).
        double highest=0;
        for (auto& k:row) for (int j=0;j<=16;++j) highest=std::max(highest,std::abs(dot(k(j/16.)-sphere.o,sphere.z))/d);
        if (highest>dmath::sin(84.5*3.14159265358979323846/180)) {
            const P c=sphere.o+m*d;
            auto spoke=[&](P a,P b) { return rolling_ball::arc(sphere.o,one(cross(a-sphere.o,b-sphere.o)),a,b); };
            for (auto& k:row) {
                const P a=k.p.front(),b=k.p.back();
                // The equator of the sector through a and the middle of the edge (an arc shorter than a semicircle).
                const P kn0=cross(a-sphere.o,k(.5)-sphere.o);
                require(norm(kn0)>0,"offset: edge of a sphere piece of length zero");
                const P kn=one(kn0);
                require(norm(cross(a-sphere.o,c-sphere.o))>1e-9*d*d && norm(cross(b-sphere.o,c-sphere.o))>1e-9*d*d,
                    "offset: spoke of a sphere piece degenerates");
                Surface s=sphere;
                s.z=dot(kn,m)>0?kn:kn*-1.;
                P x=m-s.z*dot(m,s.z);
                require(norm(x)>1e-9,"offset: sector of a sphere piece degenerates");
                s.x=one(x);
                out.push_back({s,true,{nurbs::Loop{k,spoke(b,c),spoke(c,a)}}});
            }
            continue;
        }
        out.push_back({sphere,true,{row}});
    }
    Hull hull=rolling_ball::sew(out);
    hull.deviation=std::max(r.deviation,deviation);
    return hull;
}
}

Hull convex_offset(const Hull& r,double d) {
    require(d>0,"offset: a convex solid can only grow");
    Sphere b(r,d);
    return b.make();
}
}
