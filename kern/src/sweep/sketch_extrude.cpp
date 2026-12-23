#include "blend/rolling_ball.h"
#include "boolean/patches.h"
#include "sweep/sketch_arc.h"
#include <cmath>
#include "core/libm.h"
#include "core/instr.h"

// Extrusion of a planar sketch with draft, as a closed B-rep (route round, tool for the boolean operations):
//
//   ["extrusion", {"o": point, "u": direction, "v": direction, "sketch": [node, ...], "depth": d,
//                 "draft": degrees}]
//   ["extrusion", {"o", "u", "v", "ellipse": [cx, cy, a, b], "depth", "draft"}]
//   ["extrusion", {"o", "u", "v", "sketch" | "ellipse", "by": vector}]     carried along the vector, to either side
//
// The sketch lies in the plane through o with axes u and v (perpendicular, unit); the extrusion goes over d along -(u
// x v). Nodes as for the chamber: [x, y] line to the next, [x, y, r] arc to the next (r > 0 counter-clockwise), [x, y,
// r, "large"] arc larger than a half circle. The sketch runs counter-clockwise around u x v. A node [x, y, {"degree":
// g, "poles": [[x, y], ...], "knots": [...]}] starts a B-spline to the next node with those intermediate poles
// (knots: the full clamped knot vector on [0, 1], without it: uniform); the wall above it is the ruled surface of the
// curve and its translation (a planar outline, such as a letter). Draft: every section at depth s is the sketch offset
// outward by s tan(draft) (negative: inward); a line gives a plane at that angle, an arc a cone, an ellipse the ruled
// surface of the offset ellipse (rational B-spline, fitted to 1e-11 of the size; exact without draft). With draft the
// sketch must be smooth (G1).
namespace wkern::rolling_ball {
namespace {
double number(const parameters::W& w) {
    require(w.kind=='#',"extrude: number expected");
    return std::stod(w.s);
}
P point(const parameters::W& w) {
    require(w.kind=='[' && w.a.size()==3,"extrude: point with three numbers expected");
    return {number(w.a[0]),number(w.a[1]),number(w.a[2])};
}
const parameters::W& field(const parameters::W& w,const char* name) {
    const auto* v=w.field(name);
    require(v,(std::string("extrude: field missing: ")+name).c_str());
    return *v;
}
}

nurbs::Solid extrusion(const parameters::W& w,bool labels) {
    require(w.kind=='{',"extrude: fields expected");
    P o=point(field(w,"o"));
    P u=point(field(w,"u")),v=point(field(w,"v"));
    require(norm(u)>0 && norm(v)>0,"extrude: direction of length zero");
    u=u/norm(u); v=v/norm(v);
    require(instr::abs(dot(u,v))<1e-12,"extrude: u and v not perpendicular");
    P e=cross(u,v)*-1.;
    const auto* by=w.field("by");
    if (by) {
        // Per unit of depth the whole vector. Seen from its other end the solid is carried the other way.
        require(!w.field("depth") && !w.field("draft"),"extrude: a vector instead of depth and draft");
        const P q=point(*by);
        const double rise=dot(q,e);
        require(instr::abs(rise)>1e-9*norm(q),"extrude: vector in the plane of the sketch");
        if (rise<0) o=o+q;
        e=rise<0?q*-1.:q;
    }
    const double d=by?1:number(field(w,"depth"));
    require(d>0,"extrude: depth must be positive");
    const double degrees=w.field("draft")?number(field(w,"draft")):0;
    require(instr::abs(degrees)<60,"extrude: draft out of range");
    const double t=dmath::tan(degrees*3.141592653589793/180);
    auto place=[&](double x,double y,double s) { return o+u*x+v*y+e*s; };
    std::vector<Patch> laps;
    double size=by?norm(e):d;

    if (const auto* el=w.field("ellipse")) {
        require(el->kind=='[' && el->a.size()==4,"extrude: ellipse as [cx, cy, a, b]");
        const double cx=number(el->a[0]),cy=number(el->a[1]),a=number(el->a[2]),b=number(el->a[3]);
        require(a>0 && b>0,"extrude: ellipse with positive half axes");
        size=std::max({size,a,b});
        require(a-d*instr::abs(t)>0 || t>=0,"extrude: draft makes the ellipse vanish");
        const double tau=6.283185307179586;
        // Boundary at height 0 and at depth d for piece k (of N), fraction x; the normal in the plane outward. The
        // seams on the axes exact.
        const int N=t==0?4:16;
        auto edge=[&](int k,double x,bool lower) {
            if (x>=1) { k=(k+1)%N; x=0; }
            const double q=(k+x)*tau/N;
            double c=dmath::cos(q),s=dmath::sin(q);
            if (x==0 && (k*4)%N==0) { static const double C[4]={1,0,-1,0},S[4]={0,1,0,-1}; c=C[k*4/N]; s=S[k*4/N]; }
            double px=cx+a*c,py=cy+b*s;
            if (lower && t!=0) {
                const double nx=b*c,ny=a*s,l=dmath::hypot(nx,ny);
                px+=d*t*nx/l; py+=d*t*ny/l;
            }
            return place(px,py,lower?d:0);
        };
        for (int k=0;k<N;++k) {
            if (t==0) {
                // Exact quarter ellipse: rational quadratic Bezier.
                auto quarter=[&](bool lower) {
                    const double z=lower?d:0;
                    static const double C[5]={1,0,-1,0,1},S[5]={0,1,0,-1,0};
                    const double c0=C[k],s0=S[k],c1=C[k+1],s1=S[k+1];
                    const P p0=place(cx+a*c0,cy+b*s0,z),p2=place(cx+a*c1,cy+b*s1,z);
                    const P p1=place(cx+a*(c0+c1),cy+b*(s0+s1),z);
                    return nurbs::bezier({p0,p1,p2},{1,instr::sqrt(.5),1});
                };
                laps.push_back(nurbs::ruled(quarter(false),quarter(true)));
                continue;
            }
            auto f=[&](double x) {
                const P p=edge(k,x,false),r=edge(k,x,true);
                return std::vector<double>{p.x,p.y,p.z,r.x,r.y,r.z};
            };
            auto distance=[](const std::vector<double>& x,const std::vector<double>& y) {
                return std::max(norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]}),norm(P{x[3]-y[3],x[4]-y[4],x[5]-y[5]}));
            };
            // One Bezier piece of degree 15 per sixteenth: a fillet against this face may then follow the piece
            // polynomially past its seam.
            const double tol=1e-11*size;
            auto pv=fit_degree(f,distance,tol,15,1,1);
            require(pv.error<=tol,"extrude: ruled surface of the ellipse not approximated within the bound");
            nurbs::Curve k0,k1;
            k0.g=k1.g=pv.g; k0.k=k1.k=pv.knots;
            // The poles exactly in the sketch plane and in the plane at depth d.
            for (auto& x:pv.poles) {
                P a0{x[0],x[1],x[2]},a1{x[3],x[4],x[5]};
                a0=a0-e*dot(a0-o,e); a1=a1-e*(dot(a1-o,e)-d);
                k0.p.push_back(a0); k1.p.push_back(a1);
            }
            k0.w.assign(k0.p.size(),1.); k1.w.assign(k1.p.size(),1.);
            laps.push_back(nurbs::ruled(k0,k1));
        }
        return patches::sew_patches(laps);
    }

    const auto& sch=field(w,"sketch");
    require(sch.kind=='[' && sch.a.size()>=2,"extrude: sketch as a list of nodes");
    struct Kn { double x,y,r=0; bool large=false; int degree=0; std::vector<std::pair<double,double>> poles; std::vector<double> knots; };
    std::vector<Kn> kn;
    for (auto& q:sch.a) {
        require(q.kind=='[' && q.a.size()>=2 && q.a.size()<=4,"extrude: node as [x, y] or [x, y, r]");
        Kn k{number(q.a[0]),number(q.a[1])};
        if (q.a.size()==3 && q.a[2].kind=='{') {
            const auto& sp=q.a[2];
            k.degree=int(number(field(sp,"degree")));
            require(k.degree>=1 && k.degree<=9,"extrude: degree of a B-spline 1..9");
            for (auto& p:field(sp,"poles").a) {
                require(p.kind=='[' && p.a.size()==2,"extrude: pole as [x, y]");
                k.poles.push_back({number(p.a[0]),number(p.a[1])});
                size=std::max({size,instr::abs(k.poles.back().first),instr::abs(k.poles.back().second)});
            }
            const std::size_t n=k.poles.size()+2;
            require(n>=std::size_t(k.degree+1),"extrude: too few poles for the degree");
            if (const auto* kk=sp.field("knots")) for (auto& x:kk->a) k.knots.push_back(number(x));
            else {
                k.knots.assign(k.degree+1,0.);
                const std::size_t inner=n-k.degree-1;
                for (std::size_t i=1;i<=inner;++i) k.knots.push_back(double(i)/double(inner+1));
                k.knots.insert(k.knots.end(),k.degree+1,1.);
            }
            require(k.knots.size()==n+k.degree+1 && k.knots.front()==0 && k.knots.back()==1,
                "extrude: knots of a B-spline: clamped on [0, 1], number of poles + degree + 1");
            for (std::size_t i=1;i<k.knots.size();++i) require(k.knots[i]>=k.knots[i-1],"extrude: decreasing knots");
        } else {
            if (q.a.size()>=3) k.r=number(q.a[2]);
            if (q.a.size()==4) { require(q.a[3].s=="large","extrude: the fourth field of a node is \"large\""); k.large=true; }
        }
        kn.push_back(k);
        size=std::max({size,instr::abs(k.x),instr::abs(k.y)});
    }
    const std::size_t n=kn.size();
    // First per element the directions (G1 test) and the outward normal at begin and end; then the vertices at depth d
    // once per node, so that neighboring faces share their ruling exactly.
    struct El { double mx=0,my=0,r=0,sense=0; std::pair<double,double> rb,re; };
    std::vector<El> el(n);
    for (std::size_t i=0;i<n;++i) {
        const Kn& a=kn[i];
        const Kn& b=kn[(i+1)%n];
        const double dx=b.x-a.x,dy=b.y-a.y,L=dmath::hypot(dx,dy);
        if (a.degree) {
            require(t==0,"extrude: draft with a B-spline in the sketch not supported");
            auto direction=[](double x0,double y0,double x1,double y1) {
                const double l=dmath::hypot(x1-x0,y1-y0);
                require(l>0,"extrude: coinciding poles at the end of a B-spline");
                return std::pair<double,double>{(x1-x0)/l,(y1-y0)/l};
            };
            const auto p0=a.poles.empty()?std::pair<double,double>{b.x,b.y}:a.poles.front();
            const auto p1=a.poles.empty()?std::pair<double,double>{a.x,a.y}:a.poles.back();
            el[i].rb=direction(a.x,a.y,p0.first,p0.second);
            el[i].re=direction(p1.first,p1.second,b.x,b.y);
            continue;
        }
        require(L>1e-12*size,"extrude: two equal nodes");
        if (a.r==0) { el[i].rb=el[i].re={dx/L,dy/L}; continue; }
        const double r=instr::abs(a.r);
        require(L<=2*r*(1+1e-12),"extrude: arc shorter than its chord");
        // Center left of the chord for a counter-clockwise arc smaller than a half circle; exact on the input where it
        // is rational (sweep/sketch_arc.h), so that the surface (cylinder) lies exactly on the intended axis.
        const double left=(a.r>0)!=a.large?1:-1;
        El& e=el[i];
        const auto m=sketch_arc::center_point(a.x,a.y,b.x,b.y,r,left);
        if (!m.shorter) { e.mx=m.mx; e.my=m.my; }
        else { e.mx=(a.x+b.x)/2; e.my=(a.y+b.y)/2; } // within the test above: a half circle
        e.r=r; e.sense=a.r>0?1:-1;
        auto touch=[&](double px,double py) { return std::pair<double,double>{-(py-e.my)/r*e.sense,(px-e.mx)/r*e.sense}; };
        e.rb=touch(a.x,a.y); e.re=touch(b.x,b.y);
        // Counter-clockwise arc: outside = away from the center; clockwise: towards the center.
        require(r+e.sense*d*t>0,"extrude: draft makes an arc vanish");
    }
    if (t!=0) for (std::size_t i=0;i<n;++i) {
        auto [x0,y0]=el[i].re;
        auto [x1,y1]=el[(i+1)%n].rb;
        require(instr::abs(x0*y1-x1*y0)<1e-9 && x0*x1+y0*y1>0,"extrude: sketch with draft must be smooth (G1)");
    }
    std::vector<P> J0(n),J1(n);
    for (std::size_t k=0;k<n;++k) {
        // Outward normal (right of the direction of travel), averaged over both elements.
        auto [x0,y0]=el[(k+n-1)%n].re;
        auto [x1,y1]=el[k].rb;
        double nx=(y0+y1)/2,ny=-(x0+x1)/2;
        const double l=dmath::hypot(nx,ny);
        if (l>0) { nx/=l; ny/=l; }
        J0[k]=place(kn[k].x,kn[k].y,0);
        J1[k]=t==0?place(kn[k].x,kn[k].y,d):place(kn[k].x+d*t*nx,kn[k].y+d*t*ny,d);
    }
    auto fixed=[](nurbs::Curve k,P a,P b) { k.p.front()=a; k.p.back()=b; return k; };
    // Exact surface per wall for STEP: a line gives a plane, an arc without draft a cylinder (with draft a cone, which
    // stays a B-spline). Index = patch = field after sewing.
    struct Label { int kind=-1; P c,axis; double r=0; };
    std::vector<Label> label;
    for (std::size_t i=0;i<n;++i) {
        const std::size_t j=(i+1)%n;
        const El& e=el[i];
        if (kn[i].degree) {
            nurbs::Curve k0{kn[i].degree,kn[i].knots,{},{}},k1=k0;
            k0.p.push_back(J0[i]); k1.p.push_back(J1[i]);
            for (auto [x,y]:kn[i].poles) { k0.p.push_back(place(x,y,0)); k1.p.push_back(place(x,y,d)); }
            k0.p.push_back(J0[j]); k1.p.push_back(J1[j]);
            k0.w.assign(k0.p.size(),1.); k1.w.assign(k1.p.size(),1.);
            laps.push_back(nurbs::ruled(k0,k1));
            label.emplace_back();
            continue;
        }
        if (e.r==0) {
            laps.push_back(nurbs::ruled(nurbs::line(J0[i],J0[j]),nurbs::line(J1[i],J1[j])));
            label.push_back({0});
            continue;
        }
        const P axis=cross(u,v)*e.sense;
        const P c0=place(e.mx,e.my,0),c1=place(e.mx,e.my,d);
        const double r1=e.r+e.sense*d*t;
        auto to=[&](P c,P q,double rr) { const P w=q-c; return c+w*(rr/norm(w)); };
        // Without draft the nodes lie exactly on the arc: the middle pole as intersection of the tangents
        // (sketch_arc).
        auto k0=fixed(t==0?sketch_arc(c0,axis,J0[i],J0[j]):arc(c0,axis,to(c0,J0[i],e.r),to(c0,J0[j],e.r)),J0[i],J0[j]);
        auto k1=fixed(t==0?sketch_arc(c1,axis,J1[i],J1[j]):arc(c1,axis,to(c1,J1[i],r1),to(c1,J1[j],r1)),J1[i],J1[j]);
        laps.push_back(nurbs::ruled(k0,k1));
        if (t==0 && !by) label.push_back({1,c0,axis,e.r});
        else label.emplace_back();
    }
    auto g=patches::sew_patches(laps);
    // sew_patches adds the patches in order (the closing faces after them).
    for (std::size_t i=0;labels && i<label.size() && i<g.fields.size();++i) {
        const Label& x=label[i];
        if (x.kind<0) continue;
        auto& field=g.fields[i];
        const auto J=field.patch(.5,.5);
        const P n=cross(J.du,J.dv)*(field.around?-1.:1.);
        if (!(norm(n)>0)) continue;
        auto a=std::make_shared<nurbs::Analytic>();
        if (x.kind==0) {
            a->kind=0; a->o=J.p; a->z=n/norm(n); a->x=J.du/norm(J.du); a->sense=true;
        } else {
            a->kind=1; a->o=x.c; a->z=x.axis/norm(x.axis); a->r=x.r;
            const P w=J.p-x.c-a->z*dot(J.p-x.c,a->z);
            a->x=w/norm(w);
            a->sense=dot(n,w)>0;
        }
        field.analytic=a;
    }
    return g;
}
}
