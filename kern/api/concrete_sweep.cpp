// A planar profile carried along a path of straight pieces, circular arcs and free curves (see concrete.h).
#include "concrete_parity.h"
#include "../src/core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace concrete {
using namespace parity;

namespace {
using wkern::free11::cross;
using wkern::free11::dot;
using wkern::free11::norm;

using Map=std::function<NP(NP)>;
NP one(NP v) { return v/norm(v); }

// The rotation about the line through o along the unit vector z. Quarter turns are exact.
Map rotation(NP o,NP z,double degrees) {
    double c=wkern::dmath::cos(degrees*wkern::pi_d/180),s=wkern::dmath::sin(degrees*wkern::pi_d/180);
    if (std::fmod(degrees,90.)==0) { c=std::round(c); s=std::round(s); }
    return [=](NP q) {
        const NP r=q-o,along=z*dot(r,z),across=r-along;
        return o+along+across*c+cross(z,across)*s;
    };
}

// A piece of the path: a straight line from a to b, an arc from a about the axis z through m, or a free curve.
struct Piece {
    enum { straight, arc, free } kind=straight;
    NP a,b,first,last;      // begin, end, and the directions there
    NP m,z; double degrees=0;
    nurbs::Curve c;
};
Piece piece(const nurbs::Curve& c,double size) {
    Piece p;
    p.c=c; p.a=c.p.front(); p.b=c.p.back();
    p.first=one(c.touch(0.).second); p.last=one(c.touch(1.).second);
    std::vector<NP> q;
    for (int i=0;i<=16;++i) q.push_back(c(i/16.));
    const auto s=wkern::rolling_ball::recognize(q,1e-13*std::max(1.,size));
    if (s.kind==1) { p.first=p.last=one(p.b-p.a); return p; }
    if (s.kind!=2) { p.kind=Piece::free; return p; }
    p.kind=Piece::arc;
    p.m=s.c;
    p.z=one(cross(p.a-p.m,p.first));
    // The angle from the begin over the middle to the end.
    auto turned=[&](NP x) {
        const NP u=p.a-p.m,v=x-p.m;
        const double w=wkern::dmath::atan2(dot(cross(u,v),p.z),dot(u,v))*180/wkern::pi_d;
        return w<0?w+360:w;
    };
    p.degrees=norm(p.b-p.a)<=nurbs::Solid::resolution?360:turned(p.b);
    if (const double quarters=std::round(p.degrees/90);std::abs(p.degrees-90*quarters)<1e-10) p.degrees=90*quarters;
    return p;
}
// A free curve is one piece per span: across a knot it is only finitely smooth, and a fit converges slowly there.
std::vector<nurbs::Curve> spans(const nurbs::Curve& c) {
    std::vector<double> at;
    for (double t:c.k) if (t>0 && t<1 && (at.empty() || t>at.back())) at.push_back(t);
    return cut(c,at);
}
// Arcs that go on about the same axis are one arc.
std::vector<Piece> pieces_of(const Path& path,double& size) {
    const auto curves=kernel(path);
    NP lo=curves.front().p.front(),hi=lo;
    for (auto& c:curves) for (auto& q:c.p) {
        lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
        hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
    }
    size=std::max(size,norm(hi-lo));
    std::vector<nurbs::Curve> smooth;
    for (auto& c:curves) {
        if (piece(c,size).kind!=Piece::free) smooth.push_back(c);
        else for (auto& s:spans(c)) smooth.push_back(s);
    }
    std::vector<Piece> out;
    for (auto& c:smooth) {
        const Piece p=piece(c,size);
        if (!out.empty() && p.kind==Piece::arc && out.back().kind==Piece::arc && norm(p.m-out.back().m)<=1e-12*size &&
            norm(p.z-out.back().z)<=1e-12 && out.back().degrees+p.degrees<=360) {
            out.back().degrees+=p.degrees; out.back().b=p.b; out.back().last=p.last;
        } else out.push_back(p);
    }
    return out;
}

// Where two pieces meet: the plane through o with normal n of a mitre, or nothing where the path goes on smoothly.
struct Joint { bool mitre=false; NP o,n; };
Joint joint(const Piece& before,const Piece& after) {
    Joint j;
    const NP u=before.last,v=after.first;
    if (norm(cross(u,v))<=1e-9 && dot(u,v)>0) return j;
    char reason[160];
    std::snprintf(reason,sizeof reason,"sweep: a corner of %.3g degrees in the path beside a curved piece",
                  wkern::dmath::atan2(norm(cross(u,v)),dot(u,v))*180/wkern::pi_d);
    require(before.kind==Piece::straight && after.kind==Piece::straight,reason);
    require(norm(u+v)>1e-9,"sweep: the path turns back on itself");
    j.mitre=true; j.o=after.a; j.n=one(u+v);
    return j;
}
Map onto(const Joint& j,NP d) { return [=](NP q){ return q+d*(dot(j.o-q,j.n)/dot(d,j.n)); }; }

std::vector<Path> placed(const std::vector<Path>& profile,const Map& place) {
    auto out=profile;
    for (auto& path:out) for (auto& c:path) for (auto& q:c.poles) q=cp(place(np(q)));
    return out;
}

// The faces of a piece without its caps, the last two.
void take_sides(nurbs::Solid& g,const nurbs::Solid& s) {
    require(s.fields.size()>2,"sweep: a piece without sides");
    for (std::size_t i=0;i+2<s.fields.size();++i) {
        const auto& v=s.fields[i];
        if (v.patch.gu) g.append(v.patch,v.around);
        else {
            std::vector<nurbs::Loop> loops;
            for (auto& l:v.loops) {
                auto& loop=loops.emplace_back();
                for (int id:l) {
                    const auto& c=s.edges[std::size_t(std::abs(id)-1)].curve;
                    loop.push_back(id>0?c:nurbs::times(c));
                }
            }
            g.face(loops.front(),{loops.begin()+1,loops.end()});
        }
        g.fields.back().analytic=v.analytic;
    }
}
void take_cap(nurbs::Solid& g,const nurbs::Solid& s,bool end) {
    const auto& v=s.fields[s.fields.size()-(end?1:2)];
    std::vector<nurbs::Loop> loops;
    for (auto& l:v.loops) {
        auto& loop=loops.emplace_back();
        for (int id:l) {
            const auto& c=s.edges[std::size_t(std::abs(id)-1)].curve;
            loop.push_back(id>0?c:nurbs::times(c));
        }
    }
    g.face(loops.front(),{loops.begin()+1,loops.end()});
    g.fields.back().analytic=v.analytic;
}
}

Solid sweep(const std::vector<Path>& profile,const Path& path) {
    return capture("sweep",[&]{
        require(!path.empty(),"sweep: a path without curves");
        const auto flat=planar_loops(profile,"sweep");
        double size=flat.size+norm(flat.c-np(path.front().poles.front()));
        auto track=pieces_of(path,size);
        const bool ring=norm(track.back().b-track.front().a)<=nurbs::Solid::resolution;
        // Only a profile in a plane through the axis of an arc turns into cylinders, cones and tori; another one is fitted.
        auto upright=[&](const Piece& p,const Map& place) {
            for (auto& c:flat.loops.front()) for (int i=0;i<8;++i) {
                const NP q=place(c(i/8.));
                if (std::abs(dot(q-p.m,one(cross(p.z,p.a-p.m))))>1e-9*size) return false;
            }
            return true;
        };
        if (track.size()==1 && track[0].kind==Piece::arc && track[0].degrees==360 && upright(track[0],[](NP q){ return q; }))
            return revolution(profile,cp(track[0].m),cp(track[0].z),360);
        // An arc of more than half a turn comes back beyond the plane of its own begin: two pieces, so that every pair of
        // neighbours lies on two sides of the section between them.
        for (std::size_t i=0;i<track.size();++i) if (track[i].kind==Piece::arc && track[i].degrees>180) {
            Piece second=track[i];
            auto& first=track[i];
            first.degrees/=2; second.degrees-=first.degrees;
            const Map half=rotation(first.m,first.z,first.degrees);
            second.a=first.b=half(first.a);
            second.first=first.last=one(half(first.a+first.first)-half(first.a));
            track.insert(track.begin()+std::ptrdiff_t(i)+1,second);
            ++i;
        }
        const std::size_t n=track.size();
        // joints[i]: before piece i; a path that ends where it begins has one there too.
        std::vector<Joint> joints(n+1);
        for (std::size_t i=1;i<n;++i) joints[i]=joint(track[i-1],track[i]);
        if (ring) joints[0]=joints[n]=joint(track.back(),track.front());
        const Map stays=[](NP q){ return q; };
        Map place=stays; // the motion of the profile up to the piece at hand
        std::vector<Solid> pieces;
        for (std::size_t i=0;i<n;++i) {
            const Piece& p=track[i];
            const auto here=placed(profile,place);
            Map on;
            if (p.kind==Piece::straight) {
                const NP by=p.b-p.a;
                on=[by](NP q){ return q+by; };
                pieces.push_back(prism(here,cp(by),joints[i].mitre?onto(joints[i],p.first):stays,joints[i+1].mitre?onto(joints[i+1],p.first):on));
            } else if (p.kind==Piece::arc && upright(p,place)) {
                on=rotation(p.m,p.z,p.degrees);
                pieces.push_back(revolution(here,cp(p.m),cp(p.z),p.degrees));
            } else {
                require(profile.size()==1,"sweep: a profile with holes along a free curve");
                Path along{api(p.c)};
                if (p.kind==Piece::arc) { // in arcs of at most a quarter: smooth in their parameter, so that the fit converges
                    const int parts=int(std::ceil(p.degrees/90));
                    along.clear();
                    for (int k=0;k<parts;++k)
                        along.push_back(Curve::arc(cp(p.m),cp(p.z),cp(rotation(p.m,p.z,p.degrees*k/parts)(p.a)),p.degrees/parts));
                }
                pieces.push_back(carried(here.front(),along,"sweep",&on));
            }
            if (joints[i+1].mitre) {
                const NP u=p.last,v=track[(i+1)%n].first,axis=one(cross(u,v));
                const Map turn=rotation(p.b,axis,wkern::dmath::atan2(norm(cross(u,v)),dot(u,v))*180/wkern::pi_d);
                on=[on,turn](NP q){ return turn(on(q)); };
            }
            place=[place,on](NP q){ return on(place(q)); };
        }
        if (ring) for (auto& loop:flat.loops) for (auto& c:loop) for (auto& q:c.p)
            require(norm(place(q)-q)<=1e-9*size,"sweep: the profile comes back turned at the end of the closed path");
        for (std::size_t i=0;i<n;++i) for (std::size_t j=i+2;j<n;++j) if (!(ring && i==0 && j+1==n))
            require(!overlaps(pieces[i],pieces[j]),"sweep: the solid runs into itself");
        if (n==1 && !ring) return pieces.front();
        nurbs::Solid g;
        for (auto& s:pieces) take_sides(g,shape(s,"sweep"));
        if (!ring) { take_cap(g,shape(pieces.front(),"sweep"),false); take_cap(g,shape(pieces.back(),"sweep"),true); }
        if (ring && profile.size()>1) g=pack(g,"sweep"); // all the way around a hole is a cavity
        g.check();
        require(directed_volume(g)>0,"sweep: solid oriented inward");
        return free_solid(std::move(g));
    });
}
}
