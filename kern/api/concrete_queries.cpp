// Allplan parity: queries on a solid (closest point, ray, picking edges, bounds, normal, collision). The
// display mesh points out the face or edge; the answer comes from the exact surface (Newton on the surface or
// curve), not from the mesh.
#include "concrete_parity.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace concrete {
using namespace parity;
namespace {
using wkern::free11::Jet;
constexpr double infinite=std::numeric_limits<double>::infinity();

double size_of(const Display& w) {
    if (w.points.empty()) return 1;
    float lo[3]={w.points[0],w.points[1],w.points[2]},hi[3]={lo[0],lo[1],lo[2]};
    for (std::size_t i=0;i<w.points.size();i+=3) for (int k=0;k<3;++k) {
        lo[k]=std::min(lo[k],w.points[i+std::size_t(k)]); hi[k]=std::max(hi[k],w.points[i+std::size_t(k)]);
    }
    return std::max(1e-9,length(P{double(hi[0]-lo[0]),double(hi[1]-lo[1]),double(hi[2]-lo[2])}));
}
// The mesh of a solid at a chord of 1e-4 of its size (first coarse, to know the size).
Display fine_mesh(const Solid& l) {
    double& chord=l.state()->fine_chord;
    if (!(chord>0)) chord=std::max(1e-6,2e-4*size_of(l.display(0.5)));
    return l.display(chord);
}
P angle(const Display& w,std::uint32_t i) { return {w.points[3*i],w.points[3*i+1],w.points[3*i+2]}; }

// Closest point on a triangle (Ericson).
P on_triangle(P p,P a,P b,P c) {
    const P ab=min(b,a),ac=min(c,a),ap=min(p,a);
    const double d1=inp(ab,ap),d2=inp(ac,ap);
    if (d1<=0 && d2<=0) return a;
    const P bp=min(p,b);
    const double d3=inp(ab,bp),d4=inp(ac,bp);
    if (d3>=0 && d4<=d3) return b;
    const double vc=d1*d4-d3*d2;
    if (vc<=0 && d1>=0 && d3<=0) return plus(a,mul(ab,d1/(d1-d3)));
    const P cpp=min(p,c);
    const double d5=inp(ab,cpp),d6=inp(ac,cpp);
    if (d6>=0 && d5<=d6) return c;
    const double vb=d5*d2-d1*d6;
    if (vb<=0 && d2>=0 && d6<=0) return plus(a,mul(ac,d2/(d2-d6)));
    const double va=d3*d6-d5*d4;
    if (va<=0 && (d4-d3)>=0 && (d5-d6)>=0) return plus(b,mul(min(c,b),(d4-d3)/((d4-d3)+(d5-d6))));
    const double den=1/(va+vb+vc);
    return plus(a,plus(mul(ab,vb*den),mul(ac,vc*den)));
}

// The surface of a face: evaluation, foot point, normal (outward).
struct Surface {
    const nurbs::Field& v;
    nurbs::Chart k;
    Surface(const nurbs::Field& field,P anchor):v(field),k(field,np(anchor)) {}
    bool patch() const { return v.patch.gu>0; }
    Jet op(double a,double b) const { return k.surface_area(a,b); }
    P normal(double a,double b) const {
        const Jet j=op(a,b);
        P n=cp(wkern::free11::cross(j.du,j.dv));
        if (v.around) n=mul(n,-1);
        const double l=length(n);
        return l>0?mul(n,1/l):n;
    }
    // Parameters of the point closest to q, from a start close to m.
    std::array<double,2> foot(P q,P m) const {
        double a=0,b=0;
        if (!patch()) { const NP x=k.uv(np(m)); a=x.x; b=x.y; }
        else {
            double best=infinite;
            for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                const double d=length(min(cp(op(i/16.,j/16.).p),m));
                if (d<best) { best=d; a=i/16.; b=j/16.; }
            }
        }
        for (P target:{m,q}) for (int it=0;it<60;++it) {
            const Jet j=op(a,b);
            const P r=min(target,cp(j.p)),du=cp(j.du),dv=cp(j.dv);
            const double A=inp(du,du),B=inp(du,dv),C=inp(dv,dv),x=inp(du,r),y=inp(dv,r);
            const double det=A*C-B*B;
            if (!(std::abs(det)>1e-300)) break;
            double da=(C*x-B*y)/det,db=(A*y-B*x)/det;
            double after=a+da,nb=b+db;
            if (patch()) { after=std::clamp(after,0.,1.); nb=std::clamp(nb,0.,1.); }
            const bool done=std::abs(after-a)<1e-16 && std::abs(nb-b)<1e-16;
            a=after; b=nb;
            if (done) break;
        }
        return {a,b};
    }
};

// Smallest distance from q to a triangle of face f in the mesh.
struct MeshFace { std::uint32_t first,count; };
double until_face(const Display& w,const Display::Face& f,P q,P* best=nullptr) {
    double d=infinite;
    for (std::uint32_t t=f.first;t<f.first+f.count;++t) {
        const P x=on_triangle(q,angle(w,w.triangles[3*t]),angle(w,w.triangles[3*t+1]),angle(w,w.triangles[3*t+2]));
        const double e=length(min(x,q));
        if (e<d) { d=e; if (best) *best=x; }
    }
    return d;
}
// Parameter of the point of k closest to q (sampled, then golden section around the best sample).
template<class F> double minimize(const nurbs::Curve& k,F cost) {
    const int N=128;
    int bi=0;
    double bk=infinite;
    for (int i=0;i<=N;++i) { const double c=cost(k(double(i)/N)); if (c<bk) { bk=c; bi=i; } }
    double a=std::max(0.,double(bi-1)/N),b=std::min(1.,double(bi+1)/N);
    const double g=(std::sqrt(5.)-1)/2;
    double x1=b-g*(b-a),x2=a+g*(b-a),f1=cost(k(x1)),f2=cost(k(x2));
    for (int it=0;it<200 && b-a>1e-16;++it) {
        if (f1<f2) { b=x2; x2=x1; f2=f1; x1=b-g*(b-a); f1=cost(k(x1)); }
        else { a=x1; x1=x2; f1=f2; x2=a+g*(b-a); f2=cost(k(x2)); }
    }
    double t=(a+b)/2;
    if (cost(k(0.))<=cost(k(t))) t=0;
    if (cost(k(1.))<cost(k(t))) t=1;
    return t;
}
} // namespace

namespace parity {
P face_normal(const nurbs::Solid& g,int face,P near) {
    const Surface d(g.fields[std::size_t(face)],near);
    const auto ab=d.foot(near,near);
    return d.normal(ab[0],ab[1]);
}
P face_foot(const nurbs::Solid& g,int face,P near) {
    const Surface d(g.fields[std::size_t(face)],near);
    const auto ab=d.foot(near,near);
    return cp(d.op(ab[0],ab[1]).p);
}
} // namespace parity

FootPoint closest_point(const Solid& l,P q) {
    require(!l.empty(),"closest point: empty solid");
    return capture("closest point",[&]{
        const auto& g=shape(l,"closest point");
        const Display w=fine_mesh(l);
        const double scale=size_of(w),chord=2e-4*scale;
        // Distance to the mesh per face; the faces within the best + a margin are candidates.
        std::vector<double> dv(w.faces.size());
        std::vector<P> mv(w.faces.size());
        double dm=infinite;
        for (std::size_t i=0;i<w.faces.size();++i) { dv[i]=until_face(w,w.faces[i],q,&mv[i]); dm=std::min(dm,dv[i]); }
        FootPoint best;
        best.distance=infinite;
        auto take=[&](P x,int face) {
            const double d=length(min(x,q));
            if (d<best.distance) { best.distance=d; best.point=x; best.face=face; }
        };
        for (std::size_t i=0;i<w.faces.size();++i) {
            if (dv[i]>dm+4*chord) continue;
            const auto& f=w.faces[i];
            const Surface d(g.fields[std::size_t(f.id)],f.inner);
            const auto ab=d.foot(q,mv[i]);
            const P x=cp(d.op(ab[0],ab[1]).p);
            // The foot point counts when it lies inside the (trimmed) face: close to its mesh.
            if (until_face(w,f,x)<=2*chord) take(x,f.id);
            // The edges of the face: the closest point on every curve.
            for (auto& loop:g.fields[std::size_t(f.id)].loops) for (int id:loop) {
                const auto& k=g.edges[std::size_t(std::abs(id)-1)].curve;
                const double t=minimize(k,[&](NP p){ return wkern::free11::norm(p-np(q)); });
                take(cp(k(t)),f.id);
            }
        }
        return best;
    });
}

P normal(const Solid& l,P q) {
    const auto v=closest_point(l,q);
    return capture("normal",[&]{
        const auto& g=shape(l,"normal");
        const Surface d(g.fields[std::size_t(v.face)],v.point);
        const auto ab=d.foot(v.point,v.point);
        return d.normal(ab[0],ab[1]);
    });
}

Hit cast_ray(const Solid& l,P o,P r,bool negative_first) {
    require(!l.empty(),"ray: empty solid");
    const P d=unit(r,"ray");
    return capture("ray",[&]{
        const auto& g=shape(l,"ray");
        const Display w=fine_mesh(l);
        const auto per=w.triangle_faces();
        // All intersections with the mesh (Möller-Trumbore), then refined on the surface.
        struct Cand { double t; int face; };
        std::vector<Cand> k;
        for (std::size_t t=0;t<per.size();++t) {
            const P a=angle(w,w.triangles[3*t]),b=angle(w,w.triangles[3*t+1]),c=angle(w,w.triangles[3*t+2]);
            const P e1=min(b,a),e2=min(c,a),p=uitp(d,e2);
            const double det=inp(e1,p);
            if (std::abs(det)<1e-30) continue;
            const P s=min(o,a);
            const double u=inp(s,p)/det;
            if (u<-1e-9 || u>1+1e-9) continue;
            const P qv=uitp(s,e1);
            const double v=inp(d,qv)/det;
            if (v<-1e-9 || u+v>1+1e-9) continue;
            k.push_back({inp(e2,qv)/det,per[t]});
        }
        Hit out;
        auto choose=[&](bool negative) {
            const Cand* b=nullptr;
            for (auto& x:k) if (negative?x.t<=0:x.t>=0) if (!b || std::abs(x.t)<std::abs(b->t)) b=&x;
            if (!b) return false;
            const P m=plus(o,mul(d,b->t));
            const Surface dr(g.fields[std::size_t(b->face)],m);
            auto ab=dr.foot(m,m);
            double a=ab[0],bb=ab[1],t=b->t;
            // Newton on S(a, b) = o + t d.
            for (int it=0;it<60;++it) {
                const Jet j=dr.op(a,bb);
                const P f=min(cp(j.p),plus(o,mul(d,t))),du=cp(j.du),dv=cp(j.dv),md=mul(d,-1);
                // Solve [du dv -d] x = -f (Cramer).
                const double D=inp(du,uitp(dv,md));
                if (!(std::abs(D)>1e-300)) break;
                const P mf=mul(f,-1);
                const double xa=inp(mf,uitp(dv,md))/D,xb=inp(du,uitp(mf,md))/D,xt=inp(du,uitp(dv,mf))/D;
                a+=xa; bb+=xb; t+=xt;
                if (dr.patch()) { a=std::clamp(a,0.,1.); bb=std::clamp(bb,0.,1.); }
                if (std::abs(xa)+std::abs(xb)<1e-16 && std::abs(xt)<1e-15*(1+std::abs(t))) break;
            }
            out.hit=true; out.t=t; out.face=b->face;
            out.point=cp(dr.op(a,bb).p);
            out.normal=dr.normal(a,bb);
            return true;
        };
        if (!choose(negative_first)) choose(!negative_first);
        return out;
    });
}

std::vector<EdgePick> pick_edges(const Solid& l,P o,P r,double search_radius) {
    require(!l.empty(),"pick edges: empty solid");
    require(search_radius>=0,"pick edges: negative search radius");
    const P d=unit(r,"pick edges");
    return capture("pick edges",[&]{
        const auto& g=shape(l,"pick edges");
        auto until_line=[&](NP p){ const P x=min(cp(p),o); return length(min(x,mul(d,inp(x,d)))); };
        std::vector<EdgePick> out;
        for (std::size_t i=0;i<g.edges.size();++i) {
            const auto& k=g.edges[i].curve;
            const double t=minimize(k,until_line);
            const double a=until_line(k(t));
            if (a<=search_radius) out.push_back({int(i),a,cp(k(t))});
        }
        std::stable_sort(out.begin(),out.end(),[](const EdgePick& a,const EdgePick& b){ return a.distance<b.distance; });
        return out;
    });
}

std::vector<VertexPick> pick_vertices(const Solid& l,P o,P r,double search_radius) {
    require(!l.empty(),"pick vertices: empty solid");
    const P d=unit(r,"pick vertices");
    const auto& g=shape(l,"pick vertices");
    std::vector<VertexPick> out;
    for (std::size_t i=0;i<g.points.size();++i) {
        const P x=min(cp(g.points[i]),o);
        const double a=length(min(x,mul(d,inp(x,d))));
        if (a<=search_radius) out.push_back({int(i),a,cp(g.points[i])});
    }
    std::stable_sort(out.begin(),out.end(),[](const VertexPick& a,const VertexPick& b){ return a.distance<b.distance; });
    return out;
}

int classify(const Solid& l,P q,double tol) {
    require(!l.empty() && !is_open(l),"position: not a closed solid");
    const auto v=closest_point(l,q);
    if (v.distance<=tol) return 0;
    // Inside or outside: the outward normal at the closest point points away from q when q lies inside.
    const P n=normal(l,v.point);
    return inp(n,min(q,v.point))<0?-1:1;
}

Box bounds(const Solid& l,P ex,P ey,P ez) {
    require(!l.empty(),"bounds: empty solid");
    for (P e:{ex,ey,ez}) require(std::abs(length(e)-1)<1e-12,"bounds: axes are not unit vectors");
    require(std::abs(inp(ex,ey))<1e-12 && std::abs(inp(ey,ez))<1e-12 && std::abs(inp(ez,ex))<1e-12,"bounds: axes not perpendicular");
    return capture("bounds",[&]{
        const auto& g=shape(l,"bounds");
        const P axis[3]={ex,ey,ez};
        double lo[3],hi[3];
        for (int k=0;k<3;++k) { lo[k]=infinite; hi[k]=-infinite; }
        auto take=[&](P x) { for (int k=0;k<3;++k) { const double c=inp(x,axis[k]); lo[k]=std::min(lo[k],c); hi[k]=std::max(hi[k],c); } };
        for (auto& p:g.points) take(cp(p));
        // With positive weights a curve or patch lies within the hull of its poles: can it reach beyond the bounds so far?
        auto beyond=[&](const std::vector<NP>& poles,const std::vector<double>& weights,int k,double s) {
            for (double x:weights) if (!(x>0)) return true;
            for (auto& p:poles) if (const double c=inp(cp(p),axis[k]); s>0?c>hi[k]:c<lo[k]) return true;
            return false;
        };
        // Edges: the extreme along (and against) every axis on the curve.
        for (auto& e:g.edges) for (int k=0;k<3;++k) for (double s:{1.,-1.}) if (beyond(e.curve.p,e.curve.w,k,s)) {
            const P a=mul(axis[k],s);
            take(cp(e.curve(minimize(e.curve,[&](NP p){ return -inp(cp(p),a); }))));
        }
        // Inside a face: where the normal lies along the axis (Newton on e.du = e.dv = 0), curved patches only.
        auto face_beyond=[&](const nurbs::Field& v,int k,double s) {
            for (std::size_t i=0;i<v.patch.p.size();++i) if (beyond(v.patch.p[i],v.patch.w[i],k,s)) return true;
            return false;
        };
        auto candidate=[&](const nurbs::Field& v) {
            if (!v.patch.gu || (v.analytic && (v.analytic->kind==1 || v.analytic->kind==2))) return false; // ruled surface: edge
            for (int k=0;k<3;++k) if (face_beyond(v,k,1) || face_beyond(v,k,-1)) return true;
            return false;
        };
        Display w; // the mesh only when a face needs it
        if (std::any_of(g.fields.begin(),g.fields.end(),candidate)) w=fine_mesh(l);
        const double chord=2e-4*size_of(w);
        for (auto& f:w.faces) {
            const auto& v=g.fields[std::size_t(f.id)];
            if (!candidate(v)) continue;
            const Surface dr(v,f.inner);
            for (int k=0;k<3;++k) for (double s:{1.,-1.}) if (face_beyond(v,k,s)) {
                const P a=mul(axis[k],s);
                double ba=0,bb=0,bw=-infinite;
                for (int i=0;i<=16;++i) for (int j=0;j<=16;++j) {
                    const double c=inp(cp(dr.op(i/16.,j/16.).p),a);
                    if (c>bw) { bw=c; ba=i/16.; bb=j/16.; }
                }
                double x=ba,y=bb;
                bool ok=false;
                for (int it=0;it<60;++it) {
                    const Jet j=dr.op(x,y);
                    const double F1=inp(cp(j.du),a),F2=inp(cp(j.dv),a);
                    const double h=1e-7;
                    const Jet jx=dr.op(std::min(1.,x+h),y),jy=dr.op(x,std::min(1.,y+h));
                    const double hx=std::min(1.,x+h)-x,hy=std::min(1.,y+h)-y;
                    if (!(hx>0 && hy>0)) break;
                    const double A=(inp(cp(jx.du),a)-F1)/hx,B=(inp(cp(jy.du),a)-F1)/hy;
                    const double C=(inp(cp(jx.dv),a)-F2)/hx,D=(inp(cp(jy.dv),a)-F2)/hy;
                    const double det=A*D-B*C;
                    if (!(std::abs(det)>1e-300)) break;
                    const double dx=(D*F1-B*F2)/det,dy=(A*F2-C*F1)/det;
                    x=std::clamp(x-dx,0.,1.); y=std::clamp(y-dy,0.,1.);
                    if (std::abs(dx)+std::abs(dy)<1e-15) { ok=true; break; }
                }
                if (!ok) continue;
                const P p=cp(dr.op(x,y).p);
                // Only an extreme inside the trimmed face (close to its mesh).
                if (until_face(w,f,p)<=2*chord) take(p);
            }
        }
        Box d;
        d.low={lo[0],lo[1],lo[2]};
        d.high={hi[0],hi[1],hi[2]};
        return d;
    });
}
Box bounds(const Solid& l) { return bounds(l,{1,0,0},{0,1,0},{0,0,1}); }

bool overlaps(const Solid& a,const Solid& b) {
    require(!a.empty() && !b.empty(),"overlaps: empty solid");
    require(!is_open(a) && !is_open(b),"overlaps: open sheet solid");
    const Box da=bounds(a),db=bounds(b);
    const double scale=std::max(length(min(da.high,da.low)),length(min(db.high,db.low)));
    const double tol=1e-9*scale;
    if (da.low.x>=db.high.x-tol || db.low.x>=da.high.x-tol || da.low.y>=db.high.y-tol || db.low.y>=da.high.y-tol ||
        da.low.z>=db.high.z-tol || db.low.z>=da.high.z-tol) return false;
    // The intersection (exact kernel or general boolean): a volume greater than zero is a collision.
    try {
        const Solid c=a.intersection(b);
        return c.mass().volume>1e-12*scale*scale*scale;
    } catch (const Error& f) {
        if (mentions(f.what(),{"empty","no free shell"})) return false;
    }
    // The intersection refused (coincident faces when touching along a face, or an intersection curve the
    // boolean cannot follow): a point of one boundary clearly inside the other solid is a collision; points on
    // the other boundary (touching) are not.
    for (int s=0;s<2;++s) {
        const Solid& x=s?b:a;
        const Solid& y=s?a:b;
        const Display w=x.display(1e-3*scale);
        for (std::size_t t=0;t+2<w.triangles.size();t+=3) {
            const P m=mul(plus(angle(w,w.triangles[t]),plus(angle(w,w.triangles[t+1]),angle(w,w.triangles[t+2]))),1./3);
            const Hit h=cast_ray(y,m,{0.5773502691896258,0.5773502691896258,0.5773502691896258});
            const auto v=closest_point(y,m);
            if (v.distance<=1e-6*scale) continue;
            // Inside: the first hit along the ray comes from inside (the normal points along).
            if (h.hit && inp(h.normal,P{1,1,1})>0) return true;
        }
    }
    return false;
}

bool intersects(const Solid& a,const Solid& b) {
    if (overlaps(a,b)) return true;
    const Box da=bounds(a),db=bounds(b);
    const double scale=std::max(length(min(da.high,da.low)),length(min(db.high,db.low)));
    const double tol=1e-9*scale;
    if (da.low.x>db.high.x+tol || db.low.x>da.high.x+tol || da.low.y>db.high.y+tol || db.low.y>da.high.y+tol ||
        da.low.z>db.high.z+tol || db.low.z>da.high.z+tol) return false;
    // Touching: the boundaries come within tol of each other. Begin at the closest vertices of the meshes and
    // then alternate between the closest points on both boundaries.
    const Display wa=a.display(1e-3*scale),wb=b.display(1e-3*scale);
    struct Pair { double d; P p; };
    std::vector<Pair> start;
    for (std::size_t i=0;i<wb.points.size();i+=3) {
        const P q{wb.points[i],wb.points[i+1],wb.points[i+2]};
        double d=infinite;
        for (auto& f:wa.faces) d=std::min(d,until_face(wa,f,q));
        start.push_back({d,q});
    }
    std::stable_sort(start.begin(),start.end(),[](const Pair& x,const Pair& y){ return x.d<y.d; });
    for (std::size_t s=0;s<start.size() && s<8;++s) {
        if (start[s].d>2e-3*scale) break;
        P q=start[s].p;
        for (int it=0;it<30;++it) {
            const auto pa=closest_point(a,q);
            const auto pb=closest_point(b,pa.point);
            if (length(min(pa.point,pb.point))<=tol) return true;
            if (length(min(pb.point,q))<1e-15*scale) break;
            q=pb.point;
        }
    }
    return false;
}

} // namespace concrete
