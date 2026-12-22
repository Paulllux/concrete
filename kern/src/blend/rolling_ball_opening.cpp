// Filleting all edges of a convex polyhedron with one radius r: the opening of the solid by a ball.
//
// Rossignac and Requicha (Constant-radius blending in solid modelling, 1984; Offsetting operations in solid modelling,
// 1986) write rounding as shrinking and then growing by r: R(K) = (K - B_r) + B_r, the union of all balls of radius r
// inside K. For a convex polyhedron K = intersection of half-spaces n_i.x <= c_i the shrunk solid K' = K - B_r is the
// intersection of the half-spaces n_i.x <= c_i - r |n_i| (a ball x + B_r lies in K exactly if it lies in every
// half-space). The rounded solid K' + B_r is bounded by: every side face of K' shifted by r along its normal (a part
// of the original face), a cylinder of radius r around every edge of K' and a piece of sphere of radius r around every
// vertex of K' (Steiner; the spherical polygon of the normal cone). That is the rolling ball itself, also where faces
// of K vanish (a ball that touches a face nowhere), edges arise that K does not have (the ridge of a truncated
// pyramid) or more than three faces meet at a vertex.
//
// Decided exactly: the planes of K' are fixed by the surface of each face (normal and point, doubles) and r; the
// position of a vertex of K' (three planes) against a fourth plane is the sign of a number in Q(sqrt q_i, ...), q_i =
// |n_i|² (Radical, with a filter in double before it). So touching (a plane of K' through a vertex) and four planes
// through one point are exact.
#include "blend/rolling_ball.h"
#include "exact/orientation.h"
#include "filter.h"
#include "solids/radical.h"
#include "core/libm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace wkern::rolling_ball {
namespace {
using algebra::Fraction;
using algebra::filter::binary;
using freeform::Radical;

P one_v(P a) { double l=norm(a); require(l>0,"fillet: zero direction"); return a/l; }
std::string number_v(double x) { char b[32]; std::snprintf(b,sizeof b,"%.3g",x); return b; }

// Half-space n.x <= c - r |n| with n the outward normal of the surface (not necessarily a unit vector).
struct Half {
    P n,o;
    double d=0,dmax=0;            // c - r |n| in double, and |c| + r |n| (magnitude for the error bound)
    std::array<Fraction,3> N;
    Radical D;                   // c - r sqrt(n.n), exact
};

Fraction bdot(const std::array<Fraction,3>& a,const std::array<Fraction,3>& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
std::array<Fraction,3> bcross(const std::array<Fraction,3>& a,const std::array<Fraction,3>& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
std::array<Fraction,3> bvec(P p) { return {binary(p.x),binary(p.y),binary(p.z)}; }

// Sign of n.(p - o), exact (filter in double).
int sign_dot(P n,P p,P o) {
    const double v=n.x*(p.x-o.x)+n.y*(p.y-o.y)+n.z*(p.z-o.z);
    const double g=1e-14*(std::abs(n.x)*(std::abs(p.x)+std::abs(o.x))+std::abs(n.y)*(std::abs(p.y)+std::abs(o.y))+
                          std::abs(n.z)*(std::abs(p.z)+std::abs(o.z)));
    if (v>g) return 1;
    if (v<-g) return -1;
    const auto N=bvec(n),Pp=bvec(p),O=bvec(o);
    return (N[0]*(Pp[0]-O[0])+N[1]*(Pp[1]-O[1])+N[2]*(Pp[2]-O[2])).sign();
}
// Sign of det[a, b, c], exact (filter in double).
int sign_det(P a,P b,P c) {
    const double v=dot(a,cross(b,c));
    const double g=1e-14*(std::abs(a.x)+std::abs(a.y)+std::abs(a.z))*(std::abs(b.x)+std::abs(b.y)+std::abs(b.z))*
                   (std::abs(c.x)+std::abs(c.y)+std::abs(c.z));
    if (v>g) return 1;
    if (v<-g) return -1;
    return bdot(bvec(a),bcross(bvec(b),bvec(c))).sign();
}

// Position of plane l against the vertex of planes i, j, k (det[n_i, n_j, n_k] not zero): 1 if the vertex lies outside
// half-space l, 0 on it, -1 inside. With a, b, c = n_i, n_j, n_k the vertex is x = (b x c D_i + c x a D_j + a x b D_k)
// / det, so n_l.x - D_l = (w_i D_i + w_j D_j + w_k D_k - det D_l) / det with w_i = det[n_l, b, c] and so on.
int location(const std::vector<Half>& h,int i,int j,int k,int l) {
    const P a=h[i].n,b=h[j].n,c=h[k].n,m=h[l].n;
    auto magnitude=[](P x) { return std::abs(x.x)+std::abs(x.y)+std::abs(x.z); };
    const double det=dot(a,cross(b,c)),wi=dot(m,cross(b,c)),wj=dot(m,cross(c,a)),wk=dot(m,cross(a,b));
    const double v=wi*h[i].d+wj*h[j].d+wk*h[k].d-det*h[l].d;
    const double ga=magnitude(a),gb=magnitude(b),gc=magnitude(c),gm=magnitude(m);
    const double g=1e-12*(gm*gb*gc*h[i].dmax+gm*gc*ga*h[j].dmax+gm*ga*gb*h[k].dmax+ga*gb*gc*h[l].dmax);
    const int sd=sign_det(a,b,c);
    if (v>g) return sd;
    if (v<-g) return -sd;
    const auto &A=h[i].N,&B=h[j].N,&C=h[k].N,&M=h[l].N;
    const Fraction Det=bdot(A,bcross(B,C)),Wi=bdot(M,bcross(B,C)),Wj=bdot(M,bcross(C,A)),Wk=bdot(M,bcross(A,B));
    const Radical V=Radical(Wi)*h[i].D+Radical(Wj)*h[j].D+Radical(Wk)*h[k].D-Radical(Det)*h[l].D;
    return V.sign()*sd;
}

struct Angle { std::vector<int> T; P x; double det=0; }; // det: of the unit normals of the three faces that gave x
struct Edge { int a,b,f,g; };

// Half-spaces n.x <= c - a |n| of the planes (the outward normal of each surface), exact and in double.
std::vector<Half> halves(const std::vector<Face>& faces,double shift,const std::vector<char>& open={}) {
    std::vector<Half> h(faces.size());
    for (std::size_t f=0;f<faces.size();++f) {
        const auto& d=faces[f].d;
        const double a=!open.empty() && open[f]?0:shift;
        Half& x=h[f];
        x.n=faces[f].sense?d.z:d.z*-1.;
        x.o=d.o;
        const double c=dot(x.n,x.o),ln=norm(x.n);
        x.d=c-a*ln;
        x.dmax=std::abs(c)+a*ln;
        x.N=bvec(x.n);
        const auto O=bvec(x.o);
        x.D=Radical(bdot(x.N,O))-Radical(binary(a))*Radical::root(bdot(x.N,x.N));
    }
    return h;
}

// The shrunk polyhedron K' = the intersection of the half-spaces h: the vertices (every triple of planes with
// independent normals whose intersection lies in all other half-spaces; T = all planes through that point, exact, so
// every vertex occurs once), per plane the number of vertices on it, and the edges (two vertices with at least two
// common planes that are not parallel; their side faces are the two planes with at least three vertices that contain
// both). false with a reason if K' is empty or flat, or an edge does not have two side faces.
struct Shrunk { std::vector<Half> h; std::vector<Angle> angles; std::vector<int> counts; std::vector<Edge> edges; };
bool shrink(Shrunk& K,const std::string& what,const std::string& empty,const std::string& flat,std::string& reason) {
    const auto& h=K.h;
    const int nf=int(h.size());
    auto& angles=K.angles;
    for (int i=0;i<nf;++i) for (int j=i+1;j<nf;++j) for (int k=j+1;k<nf;++k) {
        bool known=false;
        for (auto& q:angles)
            known=known || (std::binary_search(q.T.begin(),q.T.end(),i) && std::binary_search(q.T.begin(),q.T.end(),j) &&
                              std::binary_search(q.T.begin(),q.T.end(),k));
        if (known || !sign_det(h[i].n,h[j].n,h[k].n)) continue;
        std::vector<int> T{i,j,k};
        bool inner=true;
        for (int l=0;l<nf && inner;++l) {
            if (l==i || l==j || l==k) continue;
            const int s=location(h,i,j,k,l);
            if (s>0) inner=false;
            else if (s==0) T.push_back(l);
        }
        if (!inner) continue;
        std::stable_sort(T.begin(),T.end());
        const P a=h[i].n,b=h[j].n,c=h[k].n;
        const double det=dot(a,cross(b,c));
        angles.push_back({T,(cross(b,c)*h[i].d+cross(c,a)*h[j].d+cross(a,b)*h[k].d)/det,det/(norm(a)*norm(b)*norm(c))});
    }
    if (angles.empty()) { reason=empty; return false; }
    const int nh=int(angles.size());
    K.counts.assign(nf,0);
    for (auto& q:angles) for (int f:q.T) ++K.counts[f];
    for (int f=0;f<nf;++f) if (nh<4 || K.counts[f]==nh) { reason=flat; return false; }
    for (int a=0;a<nh;++a) for (int b=a+1;b<nh;++b) {
        std::vector<int> S;
        std::set_intersection(angles[a].T.begin(),angles[a].T.end(),angles[b].T.begin(),angles[b].T.end(),std::back_inserter(S));
        bool rank2=false;
        for (std::size_t x=0;x<S.size() && !rank2;++x) for (std::size_t y=x+1;y<S.size() && !rank2;++y) {
            const double u[3]={h[S[x]].n.x,h[S[x]].n.y,h[S[x]].n.z},v[3]={h[S[y]].n.x,h[S[y]].n.y,h[S[y]].n.z};
            rank2=!exact::parallel(u,v);
        }
        if (!rank2) continue;
        std::vector<int> F;
        for (int f:S) if (K.counts[f]>=3) F.push_back(f);
        if (F.size()!=2) {
            reason=what+": edge of the shrunk polyhedron between "+std::to_string(F.size())+" side faces";
            return false;
        }
        K.edges.push_back({a,b,F[0],F[1]});
    }
    return true;
}

// K' grown by R >= 0 (Steiner): every side face of K' shifted by R along its normal, a cylinder of radius R around
// every edge and a piece of sphere of radius R around every vertex (the spherical polygon of the normal cone); for R =
// 0 the polyhedron K' itself. own: the side face on the surface of its plane (shrinking and growing over the same
// size), otherwise on the plane through its first vertex. With the facts of tangency by construction: every cylinder
// touches the planes of its two side faces, every sphere piece the cylinders that run into it.
//
// open: a face o of K' that is not grown. The faces next to it are perpendicular to it (checked by the caller), so the
// image of a vertex w on o under the normal of such a face lies in o as well: the boundary of o is the sharp ring
// moved out by R, with the end arc of the cylinder through w at each corner, and w has no piece of sphere.
std::optional<Hull> build(const Shrunk& K,const std::vector<Face>& faces,double R,bool own,double size,double deviation,
                         const std::string& what,const std::string& rs,std::string& reason,const std::vector<char>& open={}) {
    const auto& h=K.h;
    const auto& angles=K.angles;
    const auto& edges=K.edges;
    const int nf=int(h.size()),nh=int(angles.size());
    // The topology of K' is exact for the surfaces as given, but the surfaces are doubles: each plane n.x = d (n a
    // unit vector) has an error of at most 16 u S, u = 2^-53 and S the largest coordinate or shift (the roundings of
    // n, of its point and of the shift). A vertex x solves three of them, so by Cramer's rule |dx| <= 3 x 16 u S /
    // |det|. An edge of K' shorter than the errors of its two ends together may not exist for the exact input (a plane
    // that nearly passes through a vertex of K'): refuse with its length. Every longer edge is a real one, however
    // short.
    double largest=size;
    for (auto& x:h) largest=std::max(largest,x.dmax/norm(x.n));
    for (auto& e:edges) {
        const double length=norm(angles[e.a].x-angles[e.b].x);
        if (length>48*0x1p-53*largest*(1/std::abs(angles[e.a].det)+1/std::abs(angles[e.b].det))) continue;
        reason=what+": the polyhedron shrunk by "+rs+" has an edge of "+number_v(length)+
              " mm (almost a tangency, not decided in the input)";
        return std::nullopt;
    }
    // Side faces of K' as rings of vertices, counter-clockwise about the outward normal.
    std::vector<P> unit_vec(nf);
    for (int f=0;f<nf;++f) unit_vec[f]=one_v(h[f].n);
    std::vector<std::vector<int>> ring_loop(nf);
    for (int f=0;f<nf;++f) if (K.counts[f]>=3) {
        std::map<int,std::vector<int>> neighbors;
        for (auto& e:edges) if (e.f==f || e.g==f) { neighbors[e.a].push_back(e.b); neighbors[e.b].push_back(e.a); }
        for (auto& [v,b]:neighbors) if (b.size()!=2) { reason=what+": side face of the shrunk polyhedron is not a ring"; return std::nullopt; }
        std::vector<int> k{neighbors.begin()->first};
        int previous=-1;
        while (true) {
            const auto& b=neighbors[k.back()];
            const int next=b[0]!=previous?b[0]:b[1];
            previous=k.back();
            if (next==k.front()) break;
            k.push_back(next);
            if (k.size()>neighbors.size()) { reason=what+": side face of the shrunk polyhedron is not a single ring"; return std::nullopt; }
        }
        if (k.size()!=neighbors.size()) { reason=what+": side face of the shrunk polyhedron is not a single ring"; return std::nullopt; }
        P nw{};
        for (std::size_t m=0;m<k.size();++m) nw=nw+cross(angles[k[m]].x,angles[k[(m+1)%k.size()]].x);
        if (dot(nw,unit_vec[f])<0) std::reverse(k.begin(),k.end());
        ring_loop[f]=k;
    }
    // Every vertex of the result is the image of a vertex w of K' under the normal of a face f (with R = 0: w itself): that
    // is its name, so that the sewing keeps two images apart however small R is.
    auto named=[&](Curve k,int u,int f,int v,int g) {
        k.a=1+(R>0?u*nf+f:u); k.b=1+(R>0?v*nf+g:v);
        return k;
    };
    // Construction: planes, cylinders and sphere pieces; the arcs once per edge, the sphere piece reverses them.
    std::vector<Piece> out;
    std::vector<Touch> facts;
    std::vector<Surface> surface(nf);
    std::map<std::pair<int,int>,std::array<int,2>> direction; // (f, g), f < g -> (u, v) as f runs through it
    auto is_open=[&](int f) { return !open.empty() && open[f]; };
    for (int f=0;f<nf;++f) {
        const auto& k=ring_loop[f];
        if (k.empty()) continue;
        nurbs::Loop loop;
        int before=-1; // on an open face: the face across the previous edge of the ring
        for (std::size_t m=0;m<k.size();++m) {
            const int u=k[m],v=k[(m+1)%k.size()];
            int g=-1;
            for (auto& e:edges) if ((e.a==u && e.b==v) || (e.a==v && e.b==u)) g=e.f==f?e.g:e.f;
            if (!is_open(f)) {
                loop.push_back(named(nurbs::line(angles[u].x+unit_vec[f]*R,angles[v].x+unit_vec[f]*R),u,f,v,f));
                if (f<g && !is_open(g)) direction[{f,g}]={u,v};
                continue;
            }
            auto corner=[&](int w,int p,int q) {
                loop.push_back(named(arc(angles[w].x,unit_vec[f],angles[w].x+unit_vec[p]*R,angles[w].x+unit_vec[q]*R),w,p,w,q));
            };
            if (m && R>0) corner(u,before,g);
            loop.push_back(named(nurbs::line(angles[u].x+unit_vec[g]*R,angles[v].x+unit_vec[g]*R),u,g,v,g));
            before=g;
            if (m+1==k.size() && R>0) {
                int first=-1;
                for (auto& e:edges) if ((e.a==k[0] && e.b==k[1]) || (e.a==k[1] && e.b==k[0])) first=e.f==f?e.g:e.f;
                corner(v,before,first);
            }
        }
        surface[f]=faces[f].d;
        if (!own && !is_open(f)) surface[f].o=angles[k[0]].x+unit_vec[f]*R;
        out.push_back(Piece{surface[f],faces[f].sense,{loop}});
    }
    if (R>0) {
        std::vector<std::vector<Curve>> arcs(nh);
        std::vector<std::vector<Surface>> tubes(nh);
        for (auto& [fg,uv]:direction) {
            const int f=fg.first,g=fg.second,u=uv[0],v=uv[1];
            const P ni=unit_vec[f],nj=unit_vec[g],xu=angles[u].x,xv=angles[v].x;
            const P axis=one_v(cross(ni,nj));
            const Curve Au=named(arc(xu,axis,xu+ni*R,xu+nj*R),u,f,u,g),Av=named(arc(xv,axis,xv+ni*R,xv+nj*R),v,f,v,g);
            Surface c;
            c.kind=Surface::cylinder; c.o=xu; c.z=one_v(xv-xu); c.r=R; c.x=one_v(ni+nj);
            // The difference of two close vertices is mostly rounding; the two faces give the direction in full.
            if (norm(xv-xu)<1e-6*size) c.z=axis*(dot(axis,xv-xu)>0?1.:-1.);
            out.push_back(Piece{c,true,{{named(nurbs::line(xv+ni*R,xu+ni*R),v,f,u,f),Au,
                                         named(nurbs::line(xu+nj*R,xv+nj*R),u,g,v,g),nurbs::times(Av)}}});
            arcs[u].push_back(nurbs::times(Au));
            arcs[v].push_back(Av);
            facts.push_back(Touch{c,surface[f]});
            facts.push_back(Touch{c,surface[g]});
            tubes[u].push_back(c);
            tubes[v].push_back(c);
        }
        for (int w=0;w<nh;++w) {
            if (std::any_of(angles[w].T.begin(),angles[w].T.end(),is_open)) continue;
            auto& b=arcs[w];
            if (b.size()<3) { reason=what+": vertex of the shrunk polyhedron with fewer than three edges"; return std::nullopt; }
            nurbs::Loop loop{b[0]};
            std::vector<bool> used(b.size(),false);
            used[0]=true;
            for (std::size_t n=1;n<b.size();++n) {
                bool ok=false;
                for (std::size_t j=0;j<b.size() && !ok;++j) if (!used[j] && b[j].a==loop.back().b) {
                    loop.push_back(b[j]); used[j]=true; ok=true;
                }
                if (!ok) { reason=what+": sphere piece around a vertex of the shrunk polyhedron not closed"; return std::nullopt; }
            }
            Surface d;
            d.kind=Surface::sphere; d.o=angles[w].x; d.r=R;
            P m{};
            for (int f:angles[w].T) if (K.counts[f]>=3) m=m+unit_vec[f];
            d.x=one_v(m);
            const P axis=std::abs(d.x.x)<=std::abs(d.x.y) && std::abs(d.x.x)<=std::abs(d.x.z)?P{1,0,0}:std::abs(d.x.y)<=std::abs(d.x.z)?P{0,1,0}:P{0,0,1};
            d.z=one_v(cross(d.x,axis));
            out.push_back(Piece{d,true,{loop}});
            for (auto& c:tubes[w]) facts.push_back(Touch{d,c});
        }
    }
    Hull created=sew(out);
    created.deviation=deviation;
    created.touch=std::move(facts);
    return created;
}
}

std::optional<Hull> opening(const Hull& r,double radius,std::string& reason) {
    reason.clear();
    const int nf=int(r.faces.size());
    if (nf<4 || nf>48 || !(radius>0)) return std::nullopt;
    for (auto& f:r.faces) if (f.d.kind!=Surface::plane || f.loops.size()!=1) return std::nullopt;
    for (auto& e:r.edges) if (e.a==e.b) return std::nullopt;
    double size=1;
    for (P p:r.points) size=std::max({size,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    // The polyhedron is convex if every vertex that does not lie on a plane lies strictly on the inner side of that
    // plane.
    std::vector<std::set<int>> op(r.points.size());
    for (int f=0;f<nf;++f) for (int id:r.faces[f].loops[0]) {
        const auto& e=r.edges[std::abs(id)-1];
        op[e.a].insert(f); op[e.b].insert(f);
    }
    Shrunk K;
    K.h=halves(r.faces,radius);
    for (int f=0;f<nf;++f)
        for (std::size_t p=0;p<r.points.size();++p)
            if (!op[p].count(f) && sign_dot(K.h[f].n,r.points[p],K.h[f].o)>=0) return std::nullopt;
    const std::string rs=number_v(radius);
    if (!shrink(K,"fillet","fillet: no ball of radius "+rs+" fits in the solid (the polyhedron shrunk by that radius is empty)",
               "fillet: the polyhedron shrunk by radius "+rs+" is flat (a ball of that radius fits only in a plane)",reason))
        return std::nullopt;
    const auto& angles=K.angles;
    const auto& edges=K.edges;
    const int nh=int(angles.size());
    // Compare with K: the same faces, edges (per pair of faces) and vertices, and only vertices with three edges: then
    // the rolling ball per edge makes the same faces (blend/rolling_ball.cpp), and that route stays.
    std::set<std::pair<int,int>> pairs;
    {
        std::vector<int> left(r.edges.size(),-1),right(r.edges.size(),-1);
        for (int f=0;f<nf;++f) for (int id:r.faces[f].loops[0]) (id>0?left:right)[std::abs(id)-1]=f;
        for (std::size_t e=0;e<r.edges.size();++e) pairs.insert({std::min(left[e],right[e]),std::max(left[e],right[e])});
    }
    int faces=0;
    for (int f=0;f<nf;++f) if (K.counts[f]>=3) ++faces;
    std::vector<int> degree(nh,0);
    bool same=faces==nf && edges.size()==r.edges.size() && nh==int(r.points.size());
    for (auto& e:edges) {
        ++degree[e.a]; ++degree[e.b];
        same=same && pairs.count({std::min(e.f,e.g),std::max(e.f,e.g)});
    }
    bool three=true;
    for (int g:degree) three=three && g==3;
    if (environment_set("WKERN_ROUND_TRACE"))
        for (int f=0;f<nf;++f) if (K.counts[f]<3) std::fprintf(stderr,"opening: face %d vanishes (touches the shrunk polyhedron in %d vertices)\n",f,K.counts[f]);
    if (same && three) return std::nullopt;
    return build(K,r.faces,radius,true,size,r.deviation,"fillet","radius "+rs,reason);
}

std::optional<Hull> half_spaces(const std::vector<Face>& faces,double a,double b,double size,std::string& reason,
                                const std::vector<char>& open) {
    reason.clear();
    require(a>=0 && b>=0,"half-spaces: shrinking and growing not negative");
    // Double planes (the same surface, the same outward sense) once: exact.
    std::vector<Face> v;
    std::vector<char> opened;
    for (std::size_t j=0;j<faces.size();++j) {
        const Face& f=faces[j];
        require(f.d.kind==Surface::plane,"half-spaces: only planar faces");
        const P n=f.sense?f.d.z:f.d.z*-1.;
        bool is_double=false;
        for (std::size_t i=0;i<v.size();++i) {
            const Face& g=v[i];
            const P m=g.sense?g.d.z:g.d.z*-1.;
            const double nn[3]={n.x,n.y,n.z},mm[3]={m.x,m.y,m.z},go[3]={g.d.o.x,g.d.o.y,g.d.o.z},fo[3]={f.d.o.x,f.d.o.y,f.d.o.z};
            if (!(exact::parallel(nn,mm) && dot(n,m)>0 && exact::perpendicular(mm,go,fo))) continue;
            is_double=true;
            if (!open.empty() && open[j]!=opened[i]) { reason="offset: an open face continues in the same plane"; return std::nullopt; }
        }
        if (!is_double) { v.push_back(f); opened.push_back(!open.empty() && open[j]); }
    }
    if (v.size()<4 || v.size()>48) { reason="offset: "+std::to_string(v.size())+" supporting planes (direct 4 to 48)"; return std::nullopt; }
    Shrunk K;
    K.h=halves(v,a,opened);
    const std::string rs=number_v(a);
    if (!shrink(K,"offset","offset: the solid shrinks away entirely (the intersection of the supporting half-spaces shifted by "+rs+" is empty)",
               "offset: the solid shrunk by "+rs+" is flat",reason))
        return std::nullopt;
    // Every face through a vertex of an open face is perpendicular to it and not open itself (exact): then the body ends
    // on the open face as a prism does, and neither the shift nor the growth of the other faces changes that plane. Without
    // growth it is enough that none of them leans over it (offset/shrink_convex.cpp).
    for (auto& w:K.angles) for (int f:w.T) if (opened[f]) for (int g:w.T) {
        const P m=K.h[f].n,n=K.h[g].n;
        if (g==f || K.counts[g]<3) continue;
        const int lean=bdot(bvec(m),bvec(n)).sign();
        if (opened[g] || lean>0 || (b>0 && lean<0)) {
            reason=b>0?"offset: a face next to an open face is not perpendicular to it":"offset: a face next to an open face leans over it";
            return std::nullopt;
        }
    }
    return build(K,v,b,false,size,0,"offset",rs,reason,opened);
}

Hull open_cavity(const Hull& r,const Hull& c) {
    Hull u=r;
    const int np=int(r.points.size()),ne=int(r.edges.size());
    u.points.insert(u.points.end(),c.points.begin(),c.points.end());
    for (auto& e:c.edges) u.edges.push_back({e.a+np,e.b+np,e.k});
    // The loops of a face of c, taken the other way round.
    auto reversed=[&](std::vector<std::vector<int>> loops) {
        for (auto& l:loops) {
            std::reverse(l.begin(),l.end());
            for (int& id:l) id=id>0?-(id+ne):-(id-ne);
        }
        return loops;
    };
    bool opened=false;
    for (auto& f:c.faces) {
        const auto loops=reversed(f.loops);
        Face* host=nullptr;
        if (f.d.kind==Surface::plane) for (std::size_t j=0;j<r.faces.size();++j) {
            const Face& g=r.faces[j];
            if (g.d.kind!=Surface::plane || !(g.d.o==f.d.o) || !(g.d.z==f.d.z) || g.sense!=f.sense) continue;
            require(!host,"cavity: two faces of the body in the plane it opens in");
            host=&u.faces[j];
        }
        opened=opened || host;
        if (host) host->loops.insert(host->loops.end(),loops.begin(),loops.end());
        else u.faces.push_back({f.d,!f.sense,loops});
    }
    require(opened,"cavity: it does not open in a planar face of the body");
    u.deviation=std::max(r.deviation,c.deviation);
    inherit_touch(u,c);
    u.mark_close_points();
    return u;
}
}
