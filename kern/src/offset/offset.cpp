// From section expression to hull (see offset/offset.h): critical heights and events, per slab the strips (one face
// per piece of the section) with the vertex curves as side edges, and the caps from the symmetric difference of the
// sections on either side of every bound height.
#include "offset/offset_internal.h"
#include "offset/openings.h"
#include "nurbs/box_tree.h"
#include "core/types.h"
#include "boolean/patches.h"
#include "exact/orientation.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <optional>
#include <string>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
constexpr double pi=3.14159265358979323846;
using free11::norm;
using Curve=nurbs::Curve;
using Sign=std::vector<std::vector<long long>>;

P unit(P a) { double l=norm(a); require(l>0,"offset: zero direction"); return a/l; }

// Merge consecutive pieces of the same generator (split by a candidate that does not stay).
void merge(std::vector<Loop>& ls) {
    for (auto& l:ls) {
        for (bool more=true;more && l.size()>1;) {
            more=false;
            for (std::size_t i=0;i<l.size();++i) {
                std::size_t j=(i+1)%l.size();
                if (l[i].key!=l[j].key || l[i].around!=l[j].around || l[i].arc!=l[j].arc) continue;
                El e=l[i];
                e.b=l[j].b;
                if (e.arc) e.dh=l[i].dh+l[j].dh;
                l[i]=e;
                l.erase(l.begin()+std::ptrdiff_t(j));
                more=true;
                break;
            }
        }
    }
}
Sign sign(const std::vector<Loop>& ls) {
    Sign t;
    for (auto& l:ls) {
        std::vector<long long> s;
        for (auto& e:l) s.push_back(e.key*2+(e.around?1:0));
        std::vector<long long> best=s;
        for (std::size_t r=1;r<s.size();++r) {
            std::vector<long long> x(s.begin()+std::ptrdiff_t(r),s.end());
            x.insert(x.end(),s.begin(),s.begin()+std::ptrdiff_t(r));
            if (x<best) best=x;
        }
        t.push_back(best);
    }
    std::stable_sort(t.begin(),t.end());
    return t;
}

// Line or circular arc from samples (exact), otherwise nothing.
struct Shape { int kind=-1; P c,n; };
Shape recognize(const std::vector<P>& m,double tol) {
    Shape v;
    P a=m.front(),b=m.back();
    if (norm(b-a)>tol) {
        P u=unit(b-a);
        bool line=true;
        for (P p:m) line=line && norm(free11::cross(p-a,u))<=tol;
        if (line) { v.kind=1; return v; }
    }
    P p=m.front(),q=m[m.size()/3],s=m[2*m.size()/3];
    P n=free11::cross(q-p,s-p);
    if (norm(n)<1e-300) return v;
    n=unit(n);
    P u=q-p,w=s-p;
    double uu=free11::dot(u,u),ww=free11::dot(w,w),uw=free11::dot(u,w),det=uu*ww-uw*uw;
    if (std::abs(det)<1e-300) return v;
    double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
    P c=p+u*al+w*be;
    double R=norm(p-c);
    for (P x:m) if (std::abs(norm(x-c)-R)>tol || std::abs(free11::dot(x-c,n))>tol) return v;
    v.kind=2; v.c=c; v.n=n;
    return v;
}

struct Builder {
    const Expr& U;
    const Layers& L;
    double size,tol,tolp,test,tolz,fit_tol;
    double deviation=0;
    Builder(const Expr& u,const Layers& l):U(u),L(l) {
        size=L.size; tol=1e-12*size; tolp=1e-10*size; test=1e-7*size; tolz=1e-12*size; fit_tol=1e-10*size;
    }
    std::vector<Loop> section(double z,int side) const {
        std::vector<El> r;
        U.raw(z,side,r);
        auto st=orders(r,[&](const El& e,double t0,double t1) { return U.edge(e,t0,t1,z,side); },tol);
        if (environment_set("WKERN_OFFSET_TRACE")) {
            std::fprintf(stderr,"section z=%.15g side %d: %zu candidates, %zu pieces\n",z,side,r.size(),st.size());
            for (auto& e:st) std::fprintf(stderr,"  %s %lld%s (%.15g,%.15g)->(%.15g,%.15g)\n",e.arc?"arc":"line",
                                          e.key,e.around?" rev":"",e.a.x,e.a.y,e.b.x,e.b.y);
        }
        auto ls=loops(st,tol);
        merge(ls);
        return ls;
    }
    // ------------------------------------------------------------ slabs and events
    void find(double lo,const Sign& tlo,double hi,const Sign& thi,std::vector<double>& out,int depth) const {
        if (tlo==thi) return;
        if (hi-lo<=1e-13*size || depth>80) { out.push_back((lo+hi)/2); return; }
        double mid=(lo+hi)/2;
        Sign tm;
        try { tm=sign(section(mid,0)); }
        catch (const Unsupported&) { out.push_back(mid); return; } // close to the event
        find(lo,tlo,mid,tm,out,depth+1);
        find(mid,tm,hi,thi,out,depth+1);
    }
    static double chart(double za,double zb,double tau) { return za+(zb-za)*(1-dmath::cos(pi*tau))/2; }

    struct Angle {
        bool seam=false,end=true;
        long long g1=0,g2=0;
        std::vector<std::pair<double,Q>> trace;
    };
    struct Glue {
        double za=0,zb=0,zm=0;
        std::vector<Loop> mid;
        std::vector<std::vector<Angle>> angle; // angle[l][k]: after piece k
    };
    Q point(const Angle& h,double z) const {
        El e1=U.element(h.g1,z);
        if (h.seam) return h.end?e1.b:e1.a;
        El e2=U.element(h.g2,z);
        std::vector<Cut> x;
        intersection_points(e1,e2,x,tol,true);
        require(!x.empty(),"offset: intersection point of two walls vanishes inside a slab");
        Q ref=h.trace.front().second;
        double dz=1e300;
        for (auto& [zz,q]:h.trace) if (std::abs(zz-z)<dz) { dz=std::abs(zz-z); ref=q; }
        std::size_t b=0;
        for (std::size_t i=1;i<x.size();++i) if (length(x[i].p-ref)<length(x[b].p-ref)) b=i;
        return x[b].p;
    }
    Angle make_angle(const El& s1,const El& s2,double zm,double za,double zb) const {
        Angle h;
        h.g1=s1.key; h.g2=s2.key;
        El r1=U.element(s1.key,zm),r2=U.element(s2.key,zm);
        Q e1=s1.around?r1.a:r1.b,b2=s2.around?r2.b:r2.a;
        if (length(s1.b-e1)<=tolp && length(s1.b-b2)<=tolp) { h.seam=true; h.end=!s1.around; return h; }
        h.trace.push_back({zm,s1.b});
        for (double target:{za,zb}) {
            Q previous=s1.b;
            const int n=64;
            for (int i=1;i<=n;++i) {
                double z=zm+(target-zm)*i/double(n);
                El a=U.element(h.g1,z),b=U.element(h.g2,z);
                std::vector<Cut> x;
                intersection_points(a,b,x,tol,true);
                if (x.empty()) break;
                std::size_t k=0;
                for (std::size_t q=1;q<x.size();++q) if (length(x[q].p-previous)<length(x[k].p-previous)) k=q;
                previous=x[k].p;
                h.trace.push_back({z,previous});
            }
        }
        return h;
    }
    // ------------------------------------------------------------ curves in space
    Curve curve3(const El& e,double z) const {
        if (!e.arc) return nurbs::line(L.three(e.a,z),L.three(e.b,z));
        return rolling_ball::arc(L.three(e.c,z),L.a*(e.dh>0?1.:-1.),L.three(e.a,z),L.three(e.b,z));
    }
    Curve angle_curve(const Angle& h,double za,double zb) {
        auto f=[&](double tau) { double z=chart(za,zb,tau); return L.three(point(h,z),z); };
        std::vector<P> m;
        for (int i=0;i<=32;++i) m.push_back(f(i/32.));
        P A=m.front(),B=m.back();
        bool straight=true;
        for (P p:m) straight=straight && length(L.two(p)-L.two(A))<=tolp;
        if (straight) return nurbs::line(A,B);
        Shape v=recognize(m,1e-11*size);
        if (v.kind==1) return nurbs::line(A,B);
        if (v.kind==2) {
            P n=v.n,mid=m[16];
            P ex=unit(A-v.c),ey=free11::cross(n,ex);
            double hm=dmath::atan2(free11::dot(mid-v.c,ey),free11::dot(mid-v.c,ex));
            double hb=dmath::atan2(free11::dot(B-v.c,ey),free11::dot(B-v.c,ex));
            if (hm<0) hm+=2*pi;
            if (hb<=1e-14) hb+=2*pi;
            if (hm>hb) n=n*-1.;
            return rolling_ball::arc(v.c,n,A,B);
        }
        auto pv=rolling_ball::fit_degree([&](double u) { P p=f(u); return std::vector<double>{p.x,p.y,p.z}; },
                                  [](const std::vector<double>& a,const std::vector<double>& b) {
                                      return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]});
                                  },fit_tol,7,2,512);
        if (!(pv.error<=fit_tol)) throw Unsupported("offset: intersection line not approximated within the bound");
        deviation=std::max(deviation,pv.error);
        Curve k;
        k.g=pv.g; k.k=pv.knots;
        for (auto& v2:pv.poles) k.p.push_back({v2[0],v2[1],v2[2]});
        k.w.assign(k.p.size(),1.);
        k.p.front()=A; k.p.back()=B;
        return k;
    }

    Hull build() {
        // Critical heights.
        std::vector<double> H;
        U.height_list(H);
        std::stable_sort(H.begin(),H.end());
        std::vector<double> h;
        for (double z:H) if (h.empty() || z-h.back()>tolz) h.push_back(z);
        // Slabs of equal structure.
        std::vector<Glue> gluing;
        std::vector<Sign> signs;
        for (std::size_t i=0;i+1<h.size();++i) {
            const double h0=h[i],h1=h[i+1];
            const int m=8;
            std::vector<double> zs;
            std::vector<Sign> ts;
            for (int k=0;k<m;++k) {
                double z=chart(h0,h1,(k+.5)/m);
                zs.push_back(z);
                ts.push_back(sign(section(z,0)));
            }
            std::vector<double> bound{h0};
            for (int k=0;k+1<m;++k) find(zs[k],ts[k],zs[k+1],ts[k+1],bound,0);
            bound.push_back(h1);
            std::stable_sort(bound.begin(),bound.end());
            // Bounds within tolz of the previous one coincide, so that the slabs join. Dropping a piece thinner than
            // tolz left a gap between two slabs whose caps were then built separately, each with only one side (a thin
            // slab holding an event, e.g. a buried post just below the offset of the plate).
            {
                std::vector<double> together{bound.front()};
                for (std::size_t q=1;q<bound.size();++q) {
                    if (bound[q]-together.back()>tolz) { together.push_back(bound[q]); continue; }
                    // h1 stays (a bound height of the neighbors); the bound before it moves, except h0 itself.
                    if (q+1==bound.size() && together.size()>1) together.back()=bound[q];
                }
                bound=together;
            }
            for (std::size_t q=0;q+1<bound.size();++q) {
                if (bound[q+1]-bound[q]<=tolz) continue;
                Glue p;
                p.za=bound[q]; p.zb=bound[q+1]; p.zm=chart(p.za,p.zb,.5);
                p.mid=section(p.zm,0);
                Sign t=sign(p.mid);
                // Same structure as the previous slab: one slab (no cap in between, because a cap changes the
                // structure).
                if (!gluing.empty() && std::abs(gluing.back().zb-p.za)<=tolz && signs.back()==t) {
                    gluing.back().zb=p.zb;
                    gluing.back().zm=chart(gluing.back().za,p.zb,.5);
                    gluing.back().mid=section(gluing.back().zm,0);
                    continue;
                }
                gluing.push_back(std::move(p));
                signs.push_back(t);
            }
        }
        if (environment_set("WKERN_OFFSET_TRACE"))
            for (auto& p:gluing) {
                std::fprintf(stderr,"slab %.12g .. %.12g: %zu loops",p.za,p.zb,p.mid.size());
                for (auto& l:p.mid) std::fprintf(stderr," %zu",l.size());
                std::fprintf(stderr,"\n");
            }
        // Vertices and their curves; pieces at the slab ends.
        struct LocalEdge { std::vector<std::vector<El>> lower,upper; std::vector<std::vector<Curve>> kr; };
        std::vector<LocalEdge> edges(gluing.size());
        std::map<long long,std::vector<Q>> points; // per height (rounded as key)
        // The height as key: the index of its bound height (the slab bounds, merged within tolz). A rounded height
        // (1e-9 of the size) merged two bounds closer together than that grid but further apart than tolz (a thin
        // slab), and then clipped edges at the vertices of the other height.
        std::vector<double> key_heights;
        for (auto& p:gluing) { key_heights.push_back(p.za); key_heights.push_back(p.zb); }
        std::stable_sort(key_heights.begin(),key_heights.end());
        {
            std::vector<double> together;
            for (double z:key_heights) if (together.empty() || z-together.back()>tolz) together.push_back(z);
            key_heights=together;
        }
        auto hkey=[&](double z) {
            auto it=std::lower_bound(key_heights.begin(),key_heights.end(),z-tolz);
            require(it!=key_heights.end() && std::abs(*it-z)<=tolz,"offset: height outside the bounds of the slabs");
            return (long long)(it-key_heights.begin());
        };
        // The name of a vertex: its bound height and its place in the outline there. Two vertices at different heights are
        // different however thin the slab between them is (a post that rises 1e-9 mm above the grown plate); within one
        // height the outline knows its points by distance only.
        std::map<long long,std::vector<std::pair<Q,int>>> named;
        int last=0;
        auto name=[&](Q q,double z) {
            auto& row=named[hkey(z)];
            for (auto& [x,n]:row) if (length(x-q)<=1e-9*size) return n;
            row.push_back({q,++last});
            return last;
        };
        auto curve=[&](const El& e,double z) {
            Curve k=curve3(e,z);
            k.a=name(e.a,z); k.b=name(e.b,z);
            return k;
        };
        for (std::size_t q=0;q<gluing.size();++q) {
            auto& p=gluing[q];
            auto& rd=edges[q];
            p.angle.resize(p.mid.size());
            for (std::size_t l=0;l<p.mid.size();++l) {
                const auto& loop=p.mid[l];
                const std::size_t n=loop.size();
                if (n==1) {
                    // A full circle: a band without vertices (possibly a point at one end).
                    rd.kr.emplace_back();
                    auto& on=rd.lower.emplace_back();
                    auto& bo=rd.upper.emplace_back();
                    for (int z2=0;z2<2;++z2) {
                        double z=z2?p.zb:p.za;
                        El r=U.element(loop[0].key,z);
                        El e=loop[0].around?r.times():r;
                        require(!e.arc || std::abs(std::abs(e.dh)-2*pi)<1e-9,"offset: loop of one piece that is not a full circle");
                        (z2?bo:on).push_back(e.arc?e:segment(e.a,e.a));
                        if (e.arc) points[hkey(z)].push_back(e.a);
                    }
                    continue;
                }
                for (std::size_t k=0;k<n;++k) p.angle[l].push_back(make_angle(loop[k],loop[(k+1)%n],p.zm,p.za,p.zb));
                auto& kr=rd.kr.emplace_back();
                for (std::size_t k=0;k<n;++k) {
                    kr.push_back(angle_curve(p.angle[l][k],p.za,p.zb));
                    kr.back().a=name(L.two(kr.back().p.front()),p.za);
                    kr.back().b=name(L.two(kr.back().p.back()),p.zb);
                }
                auto& on=rd.lower.emplace_back();
                auto& bo=rd.upper.emplace_back();
                for (std::size_t k=0;k<n;++k) {
                    for (int z2=0;z2<2;++z2) {
                        double z=z2?p.zb:p.za;
                        Q A=point(p.angle[l][(k+n-1)%n],z),B=point(p.angle[l][k],z);
                        points[hkey(z)].push_back(A);
                        El r=U.element(loop[k].key,z);
                        El e=(loop[k].around?r.times():r);
                        El s;
                        if (length(A-B)<=tolp) s=segment(A,A);
                        else if (!e.arc) { s=segment(A,B); s.key=loop[k].key; s.around=loop[k].around; }
                        else { s=e.part(A,B); }
                        (z2?bo:on).push_back(s);
                    }
                }
            }
        }
        // Caps: symmetric difference of the sections just below and just above every bound height.
        std::vector<rolling_ball::Piece> pieces;
        std::vector<double> bounds;
        for (auto& p:gluing) { bounds.push_back(p.za); bounds.push_back(p.zb); }
        std::stable_sort(bounds.begin(),bounds.end());
        std::vector<double> gh;
        for (double z:bounds) if (gh.empty() || z-gh.back()>tolz) gh.push_back(z);
        auto real=[&](const El& e) { return e.length()>tolp; };
        struct Cap { double z; std::vector<std::pair<std::vector<Loop>,bool>> faces; };
        std::vector<Cap> caps;
        for (double z:gh) {
            Loop lower,upper;
            for (std::size_t q=0;q<gluing.size();++q) {
                if (std::abs(gluing[q].zb-z)<=tolz) for (auto& l:edges[q].upper) for (auto& e:l) if (real(e)) lower.push_back(e);
                if (std::abs(gluing[q].za-z)<=tolz) for (auto& l:edges[q].lower) for (auto& e:l) if (real(e)) upper.push_back(e);
            }
            std::vector<El> raw=lower;
            raw.insert(raw.end(),upper.begin(),upper.end());
            if (raw.empty()) continue;
            std::vector<Loop> O{lower},B{upper};
            Cap cap{z,{}};
            for (int kind=0;kind<2;++kind) {
                auto st=orders(raw,[&](Q x) {
                    bool o=inner(O,x),b=inner(B,x);
                    return kind==0?(o && !b):(b && !o);
                },tol,test);
                if (st.empty()) continue;
                for (auto& e:st) { points[hkey(z)].push_back(e.a); points[hkey(z)].push_back(e.b); }
                if (environment_set("WKERN_OFFSET_TRACE")) { // trace: the pieces of this cap and the outlines they come from
                    std::fprintf(stderr,"cap z=%.17g kind %d: %zu below %zu above, %zu pieces\n",z,kind,lower.size(),upper.size(),st.size());
                    for (auto& e:st) std::fprintf(stderr,"  %s %lld%s (%.17g,%.17g)->(%.17g,%.17g)\n",e.arc?"arc":"line",e.key,e.around?" rev":"",e.a.x,e.a.y,e.b.x,e.b.y);
                    for (auto& e:raw) std::fprintf(stderr,"  raw %s %lld%s (%.17g,%.17g)->(%.17g,%.17g)\n",e.arc?"arc":"line",e.key,e.around?" rev":"",e.a.x,e.a.y,e.b.x,e.b.y);
                }
                auto ls=loops(st,tol);
                // Outer loops (counter-clockwise) with their holes.
                std::vector<std::size_t> outer;
                for (std::size_t i=0;i<ls.size();++i) if (surface_area(ls[i])>0) outer.push_back(i);
                std::vector<std::vector<Loop>> vl(outer.size());
                for (std::size_t b=0;b<outer.size();++b) vl[b].push_back(ls[outer[b]]);
                for (std::size_t i=0;i<ls.size();++i) {
                    if (surface_area(ls[i])>0) continue;
                    Q x=ls[i].front().point(.5);
                    std::size_t best=outer.size();
                    double area=1e300;
                    for (std::size_t b=0;b<outer.size();++b) {
                        double a=surface_area(ls[outer[b]]);
                        if (a<area && inner({ls[outer[b]]},x)) { area=a; best=b; }
                    }
                    require(best<outer.size(),"offset: hole in a cap without an outer loop");
                    vl[best].push_back(ls[i]);
                }
                for (auto& v:vl) cap.faces.push_back({v,kind==0});
            }
            caps.push_back(std::move(cap));
        }
        // A full circle never stays one closed edge (sewing does not recognize its direction): split in two.
        auto split_parts=[&](const El& e,double z) {
            std::vector<El> out;
            for (auto& d:split(e,points[hkey(z)],tolp)) {
                if (!(d.arc && std::abs(std::abs(d.dh)-2*pi)<1e-9)) { out.push_back(d); continue; }
                Q m=d.point(.5);
                El x=d,y=d;
                x.b=m; x.dh=d.dh/2;
                y.a=m; y.h0=d.h0+d.dh/2; y.dh=d.dh/2;
                out.push_back(x); out.push_back(y);
            }
            return out;
        };
        for (auto& cap:caps) for (auto& [ls,upper]:cap.faces) {
            rolling_ball::Piece s;
            s.d.kind=Surface::plane; s.d.o=L.three({0,0},cap.z); s.d.z=L.a; s.d.x=L.e1;
            s.sense=upper;
            for (auto& l:ls) {
                auto& loop=s.loops.emplace_back();
                std::vector<Curve> k;
                for (auto& e:l) for (auto& d:split_parts(e,cap.z)) k.push_back(curve(d,cap.z));
                if (!upper) {
                    std::reverse(k.begin(),k.end());
                    for (auto& x:k) x=nurbs::times(x);
                }
                loop=k;
            }
            pieces.push_back(std::move(s));
        }
        // Strips.
        for (std::size_t q=0;q<gluing.size();++q) {
            auto& p=gluing[q];
            auto& rd=edges[q];
            for (std::size_t l=0;l<p.mid.size();++l) {
                const auto& loop=p.mid[l];
                const std::size_t n=loop.size();
                for (std::size_t k=0;k<n;++k) {
                    rolling_ball::Piece s;
                    s.d=U.surface(loop[k].key);
                    Q m2=loop[k].point(.5);
                    P m3=L.three(m2,p.zm),N;
                    s.d.foot(m3,N,m3);
                    s.sense=free11::dot(N,L.direction(right(loop[k].touch(.5))))>0;
                    if (n==1) {
                        if (real(rd.lower[l][0])) {
                            auto& kl=s.loops.emplace_back();
                            for (auto& d:split_parts(rd.lower[l][0],p.za)) kl.push_back(curve(d,p.za));
                        }
                        if (real(rd.upper[l][0])) {
                            auto& kl=s.loops.emplace_back();
                            auto bo=split_parts(rd.upper[l][0],p.zb);
                            for (auto i=bo.size();i>0;--i) kl.push_back(curve(bo[i-1].times(),p.zb));
                        }
                        pieces.push_back(std::move(s));
                        continue;
                    }
                    nurbs::Loop k3;
                    if (real(rd.lower[l][k])) for (auto& d:split_parts(rd.lower[l][k],p.za)) k3.push_back(curve(d,p.za));
                    k3.push_back(rd.kr[l][k]);
                    if (real(rd.upper[l][k])) {
                        auto bo=split_parts(rd.upper[l][k],p.zb);
                        for (auto i=bo.size();i>0;--i) k3.push_back(curve(bo[i-1].times(),p.zb));
                    }
                    k3.push_back(nurbs::times(rd.kr[l][(k+n-1)%n]));
                    s.loops.push_back(std::move(k3));
                    pieces.push_back(std::move(s));
                }
            }
        }
        if (environment_set("WKERN_OFFSET_TRACE"))
            for (std::size_t i=0;i<pieces.size();++i) {
                const auto& s=pieces[i];
                try { (void)rolling_ball::solid(rolling_ball::sew({s})); }
                catch (const std::exception& x) {
                    std::fprintf(stderr,"face %zu kind %d sense %d o(%g,%g,%g) z(%g,%g,%g) r %g R %g: %s\n",i,int(s.d.kind),int(s.sense),
                                 s.d.o.x,s.d.o.y,s.d.o.z,s.d.z.x,s.d.z.y,s.d.z.z,s.d.r,s.d.R,x.what());
                    for (auto& l:s.loops) for (auto& k:l) {
                        P a=k(0),b=k(1),m=k(.5);
                        std::fprintf(stderr,"   g%d (%.6g,%.6g,%.6g)->(%.6g,%.6g,%.6g) m(%.6g,%.6g,%.6g)\n",k.g,a.x,a.y,a.z,b.x,b.y,b.z,m.x,m.y,m.z);
                    }
                }
            }
        Hull r=rolling_ball::sew(pieces);
        r.deviation=deviation;
        // Every edge once in each direction.
        std::vector<int> forward(r.edges.size()),back(r.edges.size());
        for (auto& v:r.faces) for (auto& l:v.loops) for (int id:l) ++(id>0?forward:back)[std::abs(id)-1];
        int error=0;
        for (std::size_t i=0;i<r.edges.size();++i) if (forward[i]!=1 || back[i]!=1) {
            ++error;
            if (environment_set("WKERN_OFFSET_TRACE")) {
                P a=r.points[r.edges[i].a],b=r.points[r.edges[i].b];
                std::fprintf(stderr,"edge %zu forward %d back %d (%g,%g,%g)-(%g,%g,%g)\n",i,forward[i],back[i],a.x,a.y,a.z,b.x,b.y,b.z);
            }
        }
        if (error) throw Unsupported("offset: shell not closed ("+std::to_string(error)+" edges)");
        // More than one connected part (an offset that splits the solid): separate solids.
        std::vector<std::size_t> group(r.faces.size()),first(r.edges.size(),r.faces.size());
        for (std::size_t j=0;j<group.size();++j) group[j]=j;
        auto locate=[&](std::size_t i) { while (group[i]!=i) i=group[i]; return i; };
        for (std::size_t j=0;j<r.faces.size();++j) for (auto& l:r.faces[j].loops) for (int id:l) {
            auto& e=first[std::size_t(std::abs(id)-1)];
            if (e==r.faces.size()) e=j; else group[locate(j)]=locate(e);
        }
        for (std::size_t j=0;j<group.size();++j) if (locate(j)!=locate(0)) r.parts=true;
        // A cavity (a part inside another) would become a solid of its own: refuse. The highest cap of a cavity is a
        // face that looks down.
        if (r.parts) {
            std::map<std::size_t,std::pair<double,bool>> top;
            for (std::size_t j=0;j<r.faces.size();++j) {
                const auto& v=r.faces[j];
                if (v.d.kind!=Surface::plane || std::abs(free11::dot(unit(v.d.z),L.a))<.5) continue;
                const double z=L.height(v.d.o);
                const bool op=(free11::dot(v.d.z,L.a)>0)==v.sense;
                auto [it,created]=top.insert({locate(j),{z,op}});
                if (!created && z>it->second.first) it->second={z,op};
            }
            for (std::size_t j=0;j<group.size();++j) {
                auto it=top.find(locate(j));
                require(it!=top.end(),"offset: separate part without a top cap");
                require(it->second.second,"offset: the result has a closed cavity (BREP_WITH_VOIDS): not supported yet");
            }
        }
        return r;
    }
};

// The face of the hull through point p (within 1e-6 of the size), otherwise -1.
// The face through p: the closest surface among the faces whose boundary box holds p. First the box around points of the edges;
// if that finds none (a curved edge reaches beyond its samples) the box around their poles, which holds the whole edge.
int locate_face(const Hull& r,P p) {
    const double size=std::max(1.,r.size()),bound=1e-6*size;
    for (bool poles:{false,true}) {
        int best=-1;
        double bd=1e300;
        for (std::size_t f=0;f<r.faces.size();++f) {
            const auto& v=r.faces[f];
            if (distance_from(p,v.d)>2*bound) continue; // also where the foot point is undetermined (the center of a tube)
            P n;
            double d=norm(v.d.foot(p,n,p)-p);
            if (d>bound) continue;
            box_tree::Box box;
            for (auto& l:v.loops) for (int id:l) {
                const auto& k=r.edges[std::abs(id)-1].k;
                if (poles) for (P x:k.p) box.take(x);
                else for (int i=0;i<=8;++i) box.take(k(i/8.));
            }
            if (!box_tree::at(box,p,bound)) continue;
            if (d<bd) { bd=d; best=int(f); }
        }
        if (best>=0) return best;
    }
    return -1;
}
// An edge of a cap as a planar element.
El face_element(const Layers& L,const Curve& k,double tol) {
    Q A=L.two(k(0)),B=L.two(k(1)),M=L.two(k(.5));
    if (length(A-B)>tol && std::abs(cross(B-A,M-A))<=tol*length(B-A)) return segment(A,B);
    Q p=A,q=M,s=B;
    if (length(A-B)<=tol) { q=L.two(k(1./3)); s=L.two(k(2./3)); }
    double d=2*cross(q-p,s-p);
    require(std::abs(d)>1e-300,"shell: edge of a cap is not a line or arc");
    Q u=q-p,w=s-p;
    double uu=dot(u,u),ww=dot(w,w);
    Q c{p.x+(w.y*uu-u.y*ww)/d,p.y+(u.x*ww-w.x*uu)/d};
    return circular_arc(c,length(A-c),A,B,cross(q-p,s-q)>0?1:-1);
}
}

Hull build(const Expr& U,const Layers& L) { return Builder(U,L).build(); }

Hull offset(const Hull& r,double d) {
    require(d!=0,"offset: distance zero");
    std::optional<Layers> L0;
    try { L0.emplace(layers_from(r)); }
    catch (const Unsupported&) {
        // Not a 2.5D solid: growing a convex solid (offset/offset_convex.cpp), otherwise the general offset
        // (offset/offset_general.cpp); if that refuses too, both reasons are given.
        if (d>0) {
            std::string reason;
            try { return convex_offset(r,d); }
            catch (const Unsupported& e) { reason=e.what(); }
            try { return general_offset(r,d); }
            catch (const std::exception& e) { throw Unsupported(reason+"; general: "+e.what()); }
        }
        // Shrinking: the general offset (the solid minus the inward sweeps, the tubes around the concave edges and the
        // spheres in their corners).
        return general_offset(r,d);
    }
    Layers& L=*L0;
    auto U=distance_sheet(L,std::abs(d),d<0,0);
    return build(*U,L);
}

std::optional<Hull> subtract_grown(const Hull& x,const Hull& b,double t) {
    const auto X=rolling_ball::solid(x);
    // An edge in pieces, so that the poles of an arc stay close to it.
    auto cut=[](Curve k) {
        std::vector<Curve> out;
        for (int i=k.g==1?1:16;i>1;--i) {
            auto [first,rest]=patches::clip(k,1./i);
            out.push_back(first); k=rest;
        }
        out.push_back(k);
        return out;
    };
    // A face lies in the box of the poles of its patch, a planar one in that of its edges (positive weights: convex hull).
    auto box=[&](const nurbs::Solid& s,const nurbs::Field& f) {
        box_tree::Box d;
        if (f.patch.gu) for (auto& b:patches::patch_boxes(f.patch)) d.take(b);
        else for (auto& l:f.loops) for (int id:l) for (auto& k:cut(s.edges[std::size_t(std::abs(id)-1)].curve)) for (P p:k.p) d.take(p);
        return d;
    };
    const double size=std::max({1.,x.size(),b.size()+t}),tolz=1e-12*size;
    for (auto& F:x.faces) {
        if (F.d.kind!=Surface::plane) continue;
        const double fz[3]={F.d.z.x,F.d.z.y,F.d.z.z};
        if (std::none_of(b.faces.begin(),b.faces.end(),[&](auto& w) {
                const double z[3]={w.d.z.x,w.d.z.y,w.d.z.z};
                return w.d.kind==Surface::plane && exact::parallel(z,fz);
            })) continue;
        const P n=unit(F.d.z)*(F.sense?1.:-1.);
        std::optional<Layers> L;
        Hull T;
        double z0=0;
        try {
            L.emplace(layers_from(b,&n));
            z0=L->height(F.d.o);
            if (z0<=L->layers.front().z0-t+tolz || z0>=L->layers.back().z1+t-tolz) continue;
            T=build(*half_sheet(distance_sheet(*L,t,false,0),z0,free11::dot(n,L->a)>0,tolz),*L);
        } catch (const std::exception&) { continue; }
        if (T.parts) continue;
        // T is connected and lies on the inner side of F. If it stays clear of every other face of x, it meets the boundary
        // of x in its cap on F alone, and that cap (clear of the edges of F, which are edges of those other faces too) lies
        // wholly inside F or wholly outside: one point decides.
        const auto B=rolling_ball::solid(T);
        box_tree::Box all;
        for (auto& f:B.fields) all.take(box(B,f));
        const double margin=tolz+x.deviation+T.deviation;
        bool free=true;
        for (auto& f:X.fields) {
            const auto* a=f.analytic.get();
            const bool same=a && a->kind==0 && a->o==F.d.o && a->z==F.d.z && a->sense==F.sense;
            free=free && (same || !box_tree::touches(box(X,f),all,margin));
        }
        if (!free) continue;
        // A piece of an edge of F whose box is clear of that of T turns around a point of the cap as its chord does.
        std::vector<Loop> outline;
        for (auto& l:F.loops) {
            auto& o=outline.emplace_back();
            for (int id:l) {
                const Curve& e=x.edges[std::size_t(std::abs(id)-1)].k;
                for (auto& k:cut(id>0?e:nurbs::times(e))) {
                    box_tree::Box d;
                    for (P p:k.p) d.take(p);
                    free=free && !box_tree::touches(d,all,margin);
                    o.push_back(segment(L->two(k.p.front()),L->two(k.p.back())));
                }
            }
        }
        bool inside=free;
        int caps=0;
        for (auto& f:T.faces) {
            if (f.d.kind!=Surface::plane || std::abs(free11::dot(unit(f.d.z),L->a))<.5 || std::abs(L->height(f.d.o)-z0)>tolz) continue;
            const auto& e=T.edges[std::size_t(std::abs(f.loops.front().front())-1)];
            inside=inside && inner(outline,L->two(T.points[e.a]));
            f.d=F.d; f.sense=F.sense;
            ++caps;
        }
        if (caps && inside) return rolling_ball::open_cavity(x,T);
    }
    return std::nullopt;
}

Hull shell(const Hull& r,const std::vector<P>& open,double t,const std::vector<std::pair<P,double>>& own) {
    require(t>0,"shell: thickness must be positive");
    std::optional<Layers> L0;
    try { L0.emplace(layers_from(r)); }
    catch (const Unsupported& e) {
        // Not a 2.5D solid: the general shell (offset/offset_general.cpp), the cavity being the solid extended over
        // the open faces and shrunk by t.
        if (!own.empty()) throw Unsupported(std::string("shell: a thickness per face: ")+e.what());
        try { return general_shell(r,open,t); }
        catch (const std::exception& e2) { throw Unsupported(std::string(e.what())+"; general: "+e2.what()); }
    }
    Layers& L=*L0;
    const double tol=1e-9*L.size;
    // Where a face has its own thickness s, the cavity is that of the solid with this face moved in by s - t.
    Hull moved;
    for (auto& [p,s]:own) {
        require(s>0,"shell: thickness must be positive");
        if (s!=t) moved=translate_faces(moved.faces.empty()?r:moved,{p},t-s);
    }
    const Hull& c=moved.faces.empty()?r:moved;
    const Layers C=moved.faces.empty()?L:layers_from(c,&L.a);
    // That solid extended by 2t over every open cap (perpendicular to the axis).
    std::vector<Layer> extra;
    for (P p:open) {
        int f=locate_face(c,p);
        require(f>=0,own.empty()?"shell: no face through a chosen point"
                                :"shell: the chosen point of an open face does not lie inside the walls");
        const auto& v=c.faces[f];
        require(v.d.kind==Surface::plane && std::abs(free11::dot(unit(v.d.z),L.a))>1-1e-12,
            "shell: open face not perpendicular to the axis of the 2.5D solid");
        const bool op=free11::dot(v.d.z,L.a)*(v.sense?1:-1)>0;
        const double z=L.height(v.d.o);
        Layer lg;
        lg.z0=op?z:z-2*t; lg.z1=op?z+2*t:z;
        for (auto& loop:v.loops) {
            Loop l;
            for (int id:loop) {
                const auto& e=c.edges[std::abs(id)-1];
                El x=face_element(L,id>0?e.k:nurbs::times(e.k),tol);
                l.push_back(x);
            }
            if (!op) {
                Loop y;
                for (auto i=l.size();i>0;--i) y.push_back(l[i-1].times());
                l=y;
            }
            lg.loops.push_back(l);
            lg.face.push_back(std::vector<int>(l.size(),-1));
        }
        extra.push_back(std::move(lg));
    }
    // Union per layer.
    Layers V;
    V.e1=L.e1; V.e2=L.e2; V.a=L.a; V.size=L.size;
    std::vector<double> z;
    for (auto& l:C.layers) { z.push_back(l.z0); z.push_back(l.z1); }
    for (auto& l:extra) { z.push_back(l.z0); z.push_back(l.z1); }
    std::stable_sort(z.begin(),z.end());
    std::vector<double> h;
    for (double x:z) if (h.empty() || x-h.back()>tol) h.push_back(x);
    for (std::size_t i=0;i+1<h.size();++i) {
        const double mid=(h[i]+h[i+1])/2;
        std::vector<const Layer*> source;
        for (auto& l:C.layers) if (l.z0<mid && mid<l.z1) source.push_back(&l);
        for (auto& l:extra) if (l.z0<mid && mid<l.z1) source.push_back(&l);
        Layer lg;
        lg.z0=h[i]; lg.z1=h[i+1];
        if (source.size()==1) { lg.loops=source[0]->loops; lg.face=source[0]->face; }
        else if (source.size()>1) {
            std::vector<El> raw;
            for (auto* b:source) for (auto& l:b->loops) for (auto& e:l) raw.push_back(e);
            auto st=orders(raw,[&](Q x) { for (auto* b:source) if (inner(b->loops,x)) return true; return false; },
                          1e-12*L.size,1e-7*L.size);
            lg.loops=loops(st,1e-12*L.size);
            for (auto& l:lg.loops) lg.face.push_back(std::vector<int>(l.size(),-1));
        }
        V.layers.push_back(std::move(lg));
    }
    // Two consecutive layers with the same region: one layer.
    auto same=[&](const Layer& a,const Layer& b) {
        std::size_t after=0,nb=0;
        for (auto& l:a.loops) after+=l.size();
        for (auto& l:b.loops) nb+=l.size();
        if (after!=nb) return false;
        for (auto& l:a.loops) for (auto& e:l) {
            bool ok=false;
            for (auto& m:b.loops) for (auto& f:m)
                ok=ok || (e.arc==f.arc && length(e.a-f.a)<=tol && length(e.b-f.b)<=tol && length(e.point(.5)-f.point(.5))<=tol);
            if (!ok) return false;
        }
        return true;
    };
    std::vector<Layer> together;
    for (auto& l:V.layers) {
        if (!together.empty() && same(together.back(),l)) { together.back().z1=l.z1; continue; }
        together.push_back(l);
    }
    V.layers=together;
    auto U=difference(solid_sheet(L,0),distance_sheet(V,t,true,1),1);
    return build(*U,L);
}

Hull draft(const Hull& r,const std::vector<P>& points,P pull,P neutral,double degrees) {
    require(norm(pull)>0,"draft: pull direction zero");
    P tr=unit(pull);
    Layers L=layers_from(r,&tr);
    const double c=free11::dot(tr,L.a);
    require(std::abs(c)>1-1e-12,"draft: pull direction not along the axis of the 2.5D solid");
    std::vector<char> chosen(r.faces.size(),0);
    for (P p:points) {
        int f=locate_face(r,p);
        require(f>=0,"draft: no face through a chosen point");
        const auto& v=r.faces[f];
        require(!(v.d.kind==Surface::plane && std::abs(free11::dot(unit(v.d.z),L.a))>.5),
            "draft: a cap (perpendicular to the pull direction) cannot be drafted");
        chosen[f]=1;
    }
    const double k=-dmath::tan(degrees*pi/180)*(c>0?1:-1);
    auto U=draft_sheet(L,chosen,k,L.height(neutral),0);
    Hull u=build(*U,L);
    u.touch=draft_touch(r,L,chosen,k,L.height(neutral));
    return u;
}

// The chosen faces (a point in each), completed with neighbors on the same surface (a cylinder the hull holds in two
// halves, a plane in pieces): the user chooses one face, the kernel sees two.
std::vector<char> choose_faces(const Hull& r,const std::vector<P>& points,const char* what) {
    std::vector<char> chosen(r.faces.size(),0);
    for (P p:points) {
        const int f=locate_face(r,p);
        require(f>=0,(std::string(what)+": no face through a chosen point").c_str());
        chosen[std::size_t(f)]=1;
    }
    const double tol=1e-9*std::max(1.,r.size());
    auto same=[&](const rolling_ball::Face& a,const rolling_ball::Face& b) {
        if (a.d.kind!=b.d.kind || a.sense!=b.sense) return false;
        const P za=unit(a.d.z),zb=unit(b.d.z);
        if (a.d.kind==Surface::plane)
            return norm(za-zb)<=1e-12 && std::abs(free11::dot(b.d.o-a.d.o,za))<=tol;
        if (a.d.kind==Surface::cylinder) {
            const P d=b.d.o-a.d.o;
            return norm(free11::cross(za,zb))<=1e-12 && std::abs(a.d.r-b.d.r)<=tol && norm(d-za*free11::dot(d,za))<=tol;
        }
        return false;
    };
    std::vector<std::vector<std::size_t>> at(r.edges.size());
    for (std::size_t f=0;f<r.faces.size();++f) for (auto& l:r.faces[f].loops) for (int id:l) at[std::size_t(std::abs(id)-1)].push_back(f);
    for (bool more=true;more;) {
        more=false;
        for (auto& row:at) for (std::size_t a:row) for (std::size_t b:row)
            if (chosen[a] && !chosen[b] && same(r.faces[a],r.faces[b])) { chosen[b]=1; more=true; }
    }
    return chosen;
}

Hull translate_faces(const Hull& r,const std::vector<P>& points,double d) {
    require(d!=0,"move faces: zero distance");
    Layers L=layers_from(r);
    const double tol=1e-9*L.size;
    std::vector<char> walls(r.faces.size(),0),cap(r.faces.size(),0);
    const auto choice=choose_faces(r,points,"move faces");
    // A cap: face perpendicular to the axis; sense +1 if the outward normal points along the axis.
    auto cap_sense=[&](const rolling_ball::Face& v) {
        if (v.d.kind!=Surface::plane || std::abs(free11::dot(unit(v.d.z),L.a))<=.5) return 0;
        return free11::dot(v.d.z,L.a)*(v.sense?1:-1)>0?1:-1;
    };
    for (std::size_t f=0;f<r.faces.size();++f) if (choice[f]) (cap_sense(r.faces[f])?cap:walls)[f]=1;
    // Chosen caps: the layer bound at their height moves by d along their outward normal. That works if all caps at
    // that height are chosen and have the same sense (the layer above then lies inside the one below, or the reverse).
    std::vector<std::pair<double,int>> bounds;
    for (std::size_t f=0;f<r.faces.size();++f) if (cap[f]) {
        const double z=L.height(r.faces[f].d.o);
        const int s=cap_sense(r.faces[f]);
        bool created=true;
        for (auto& g:bounds) created=created && std::abs(g.first-z)>tol;
        if (!created) continue;
        for (std::size_t h=0;h<r.faces.size();++h) {
            const int sh=cap_sense(r.faces[h]);
            if (!sh || std::abs(L.height(r.faces[h].d.o)-z)>tol) continue;
            require(sh==s,"move faces: at the height of a chosen cap there is also a cap of the other sense");
            require(cap[h],"move faces: not all caps at the same height chosen");
        }
        bounds.push_back({z,s});
    }
    for (auto [z,s]:bounds) {
        int lower=-1,upper=-1;
        for (std::size_t j=0;j<L.layers.size();++j) {
            if (std::abs(L.layers[j].z1-z)<=tol) lower=int(j);
            if (std::abs(L.layers[j].z0-z)<=tol) upper=int(j);
        }
        const double z2=z+s*d;
        require(s>0?lower>=0:upper>=0,"move faces: cap not on a layer bound");
        if (lower>=0) require(z2>L.layers[std::size_t(lower)].z0+tol,"move faces: a layer vanishes");
        if (upper>=0) require(z2<L.layers[std::size_t(upper)].z1-tol,"move faces: a layer vanishes");
        if (lower>=0) L.layers[std::size_t(lower)].z1=z2;
        if (upper>=0) L.layers[std::size_t(upper)].z0=z2;
    }
    const bool wall=std::find(walls.begin(),walls.end(),char(1))!=walls.end();
    auto U=wall?shifted_sheet(L,walls,d,0):solid_sheet(L,0);
    return build(*U,L);
}

Hull remove_faces(const Hull& r,const std::vector<P>& points) {
    Layers L=layers_from(r);
    const auto chosen=choose_faces(r,points,"delete faces");
    for (std::size_t f=0;f<r.faces.size();++f) if (chosen[f]) {
        const auto& v=r.faces[f];
        require(!(v.d.kind==Surface::plane && std::abs(free11::dot(unit(v.d.z),L.a))>.5),
            "delete faces: a cap (perpendicular to the axis of the 2.5D solid) not yet, only walls");
    }
    auto U=without_sheet(L,chosen,0);
    return build(*U,L);
}
}
