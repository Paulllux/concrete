#include "blend/rolling_ball.h"
#include <algorithm>
#include <cmath>
#include <string>
#include "core/libm.h"

// Mill a chamber (engraving, recess) into a planar face of the body (see blend/rolling_ball.h).
//
// The sketch lies in the plane through o, spanned by u and v; u x v is the outward normal of the host face. The
// chamber goes over the depth against that normal. The host face gets the sketch as a hole, the floor is the
// sketch at depth, every sketch edge gives a wall: a plane for a line, a cylinder for an arc. The sketch must
// lie inside the host face without touching its edge, and the chamber may not cut another face; otherwise the
// kernel refuses.
namespace wkern::rolling_ball {
namespace {
P one(P a) { double l=norm(a); require(l>0,"chamber: zero direction"); return a/l; }

struct Edge2 { P a,b; bool arc=false; P c; bool ccw=true; double r=0; };

// Point in polygon in (u, v).
bool inner(const std::vector<std::pair<double,double>>& g,double x,double y) {
    bool in=false;
    for (std::size_t i=0,j=g.size()-1;i<g.size();j=i++)
        if ((g[i].second>y)!=(g[j].second>y) &&
            x<(g[j].first-g[i].first)*(y-g[i].second)/(g[j].second-g[i].second)+g[i].first) in=!in;
    return in;
}
}

Hull chamber(const Hull& r,const Chamber& k) {
    require(k.depth>0,"chamber: depth must be positive");
    require(k.sketch.size()>=2,"chamber: sketch with too few nodes");
    const double size=r.size(),tol=1e-9*std::max(1.,size);
    const P u=one(k.u),v0=k.v-u*dot(k.v,u);
    const P v=one(v0),n=cross(u,v);
    auto in3=[&](double x,double y) { return k.o+u*x+v*y; };
    // Sketch edges in 3D.
    std::vector<Edge2> edges;
    const std::size_t m=k.sketch.size();
    for (std::size_t i=0;i<m;++i) {
        auto& p=k.sketch[i];
        auto& q=k.sketch[(i+1)%m];
        Edge2 e;
        e.a=in3(p.x,p.y); e.b=in3(q.x,q.y);
        require(norm(e.b-e.a)>tol,"chamber: two equal nodes in the sketch");
        if (p.r!=0) {
            // Arc to the next node: center left of the chord when counterclockwise.
            double R=std::abs(p.r),L=norm(e.b-e.a);
            require(R>L/2*(1-1e-12),"chamber: arc radius smaller than half the chord");
            double h=std::sqrt(std::max(0.,R*R-L*L/4));
            P mid=(e.a+e.b)/2,t=one(e.b-e.a),left=cross(n,t);
            bool ccw=p.r>0;
            // A small arc has its center on the inner side of the turning direction.
            double z=(ccw!=p.large)?1:-1;
            e.arc=true; e.c=mid+left*(z*h); e.ccw=ccw; e.r=R;
        }
        edges.push_back(e);
    }
    auto curve=[&](const Edge2& e,P translate) {
        if (!e.arc) return nurbs::line(e.a+translate,e.b+translate);
        return arc(e.c+translate,e.ccw?n:n*-1.,e.a+translate,e.b+translate);
    };
    // Make it counterclockwise about n.
    {
        double area=0;
        std::vector<P> s;
        for (auto& e:edges) { Curve c=curve(e,{}); for (int j=0;j<32;++j) s.push_back(c(j/32.)); }
        for (std::size_t i=0;i<s.size();++i) area+=dot(cross(s[i]-k.o,s[(i+1)%s.size()]-k.o),n);
        if (area<0) {
            std::reverse(edges.begin(),edges.end());
            for (auto& e:edges) { std::swap(e.a,e.b); e.ccw=!e.ccw; }
        }
    }
    // The host face: a planar face through o with normal n (outward).
    auto piece=pieces(r);
    int guest=-1;
    for (std::size_t f=0;f<r.faces.size();++f) {
        auto& d=r.faces[f].d;
        if (d.kind!=Surface::plane) continue;
        P nf=r.faces[f].sense?d.z:d.z*-1.;
        if (norm(cross(nf,n))>1e-9 || dot(nf,n)<0 || std::abs(dot(k.o-d.o,d.z))>tol) continue;
        // Does the sketch lie inside the outer loop and outside the holes?
        bool ok=true;
        double distance=1e300;
        std::vector<std::pair<double,double>> outer;
        std::vector<std::vector<std::pair<double,double>>> holes;
        for (std::size_t li=0;li<piece[f].loops.size();++li) {
            std::vector<std::pair<double,double>> g;
            for (auto& c:piece[f].loops[li]) for (int j=0;j<64;++j) {
                P q=c(j/64.)-k.o;
                g.push_back({dot(q,u),dot(q,v)});
            }
            double a=0;
            for (std::size_t i=0;i<g.size();++i) { auto& p=g[i]; auto& q=g[(i+1)%g.size()]; a+=p.first*q.second-q.first*p.second; }
            if (a>0 && outer.empty()) outer=g; else holes.push_back(g);
            for (auto& e:edges) {
                Curve c=curve(e,{});
                for (int j=0;j<=64;++j) {
                    P q=c(j/64.)-k.o;
                    for (auto& p:g) distance=std::min(distance,dmath::hypot(dot(q,u)-p.first,dot(q,v)-p.second));
                }
            }
        }
        if (outer.empty()) continue;
        for (auto& e:edges) {
            Curve c=curve(e,{});
            for (int j=0;j<64 && ok;++j) {
                P q=c(j/64.)-k.o;
                double x=dot(q,u),y=dot(q,v);
                ok=inner(outer,x,y);
                for (auto& g:holes) ok=ok && !inner(g,x,y);
            }
        }
        if (!ok) continue;
        require(distance>1e-6*std::max(1.,size),"chamber: sketch touches the edge of the host face");
        require(guest<0,"chamber: sketch in more than one face");
        guest=int(f);
    }
    require(guest>=0,"chamber: no planar face that contains the sketch");
    // No other face may touch the chamber: bounding boxes.
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    auto take=[&](P p) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    };
    for (auto& e:edges) {
        Curve c=curve(e,{});
        for (int j=0;j<=64;++j) { take(c(j/64.)-n*(k.depth*1e-6)); take(c(j/64.)-n*k.depth); }
    }
    for (std::size_t f=0;f<piece.size();++f) {
        if (int(f)==guest) continue;
        P a{1e300,1e300,1e300},b{-1e300,-1e300,-1e300};
        for (auto& l:piece[f].loops) for (auto& c:l) for (int j=0;j<=32;++j) {
            P p=c(j/32.);
            a={std::min(a.x,p.x),std::min(a.y,p.y),std::min(a.z,p.z)};
            b={std::max(b.x,p.x),std::max(b.y,p.y),std::max(b.z,p.z)};
        }
        bool loose=a.x>hi.x+tol || b.x<lo.x-tol || a.y>hi.y+tol || b.y<lo.y-tol || a.z>hi.z+tol || b.z<lo.z-tol;
        require(loose,"chamber: the chamber comes near another face (bounding boxes overlap)");
    }
    // New faces.
    const P down=n*-k.depth;
    nurbs::Loop hole,floor;
    for (auto it=edges.rbegin();it!=edges.rend();++it) hole.push_back(nurbs::times(curve(*it,{})));
    for (auto& e:edges) floor.push_back(curve(e,down));
    piece[guest].loops.push_back(hole);
    Surface floor_slab;
    floor_slab.kind=Surface::plane; floor_slab.o=k.o+down; floor_slab.z=n; floor_slab.x=u;
    piece.push_back(Piece{floor_slab,true,{floor}});
    for (auto& e:edges) {
        Surface d;
        bool sense=true;
        if (!e.arc) {
            d.kind=Surface::plane; d.o=e.a; d.z=one(cross(n,e.b-e.a)); d.x=one(e.b-e.a);
        } else {
            d.kind=Surface::cylinder; d.o=e.c; d.z=n; d.x=one(e.a-e.c); d.r=e.r;
            sense=!e.ccw; // counterclockwise: the chamber lies inside the cylinder
        }
        nurbs::Loop loop{curve(e,{}),nurbs::line(e.b,e.b+down),nurbs::times(curve(e,down)),nurbs::line(e.a+down,e.a)};
        piece.push_back(Piece{d,sense,{loop}});
    }
    Hull created=sew(piece);
    created.deviation=r.deviation;
    return created;
}
}
