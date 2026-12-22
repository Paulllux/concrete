// The faces that close the openings chosen faces leave behind (see offset/openings.h).
#include "offset/openings.h"
#include "boolean/patches.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>
#include "core/libm.h"

namespace wkern::noffset {
namespace {
using rolling_ball::Face;
using rolling_ball::Hull;
using rolling_ball::Surface;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;
constexpr double pi=3.14159265358979323846;
using UV=std::array<double,2>;

std::size_t index(int id) { return std::size_t(std::abs(id)-1); }
P unit_of(P a) { const double l=norm(a); require(l>0,"zero direction"); return a/l; }
P outward(const Face& v,P q) { P n; v.d.foot(q,n,q); return v.sense?n:n*-1.; }

// Coordinates on a surface in which its outward side is seen counterclockwise: (x, y) in a plane, the angle about the axis and
// the height on a cylinder or cone, the two angles on a torus, and on a sphere the stereographic projection from `pole`.
struct Chart {
    Surface d;
    P x,y,pole;
    bool mirrored;
    Chart(const Face& v,P away):d(v.d),mirrored(!v.sense) {
        const P z=d.kind==Surface::sphere?unit_of(away-d.o):unit_of(d.z);
        pole=z;
        x=unit_of(cross(std::abs(z.x)<.9?P{1,0,0}:P{0,1,0},z));
        y=d.kind==Surface::sphere?cross(x,z):cross(z,x);
    }
    double period(int k) const { // 0: none
        if (d.kind==Surface::torus) return 2*pi;
        return k==0 && (d.kind==Surface::cylinder || d.kind==Surface::cone)?2*pi:0;
    }
    UV at(P p) const {
        const P e=p-d.o;
        const double a=dot(e,x),b=dot(e,y),h=dot(e,pole);
        UV q{a,b};
        if (d.kind==Surface::sphere) { const double k=1/(d.r-h); q={a*k,b*k}; }
        else if (d.kind==Surface::torus) q={dmath::atan2(b,a),dmath::atan2(h,dmath::hypot(a,b)-d.R)};
        else if (d.kind!=Surface::plane) q={dmath::atan2(b,a),h};
        if (mirrored) q[1]=-q[1];
        return q;
    }
};

// A loop in the coordinates of its surface, unrolled over the periods, and how often it goes round each of them.
struct Unrolled {
    std::vector<int> loop;
    std::vector<UV> q;
    std::array<int,2> turns{};
    double area=0;
    bool closed() const { return !turns[0] && !turns[1]; }
};
Unrolled unroll(const Hull& r,const std::vector<int>& loop,const Chart& c) {
    constexpr int n=64; // per edge
    Unrolled u;
    u.loop=loop;
    for (int id:loop) for (int i=0;i<n;++i) {
        UV q=c.at(r.edges[index(id)].k(id>0?double(i)/n:1-double(i)/n));
        if (!u.q.empty()) for (int k=0;k<2;++k) if (const double t=c.period(k); t>0) q[k]+=t*std::round((u.q.back()[k]-q[k])/t);
        u.q.push_back(q);
    }
    for (int k=0;k<2;++k) if (const double t=c.period(k); t>0) u.turns[k]=int(std::lround((u.q.back()[k]-u.q.front()[k])/t));
    for (std::size_t i=0;i<u.q.size();++i) {
        const UV &a=u.q[i],&b=u.q[(i+1)%u.q.size()];
        u.area+=(a[0]*b[1]-a[1]*b[0])/2;
    }
    return u;
}
// Does q lie in the disc inside a loop that does not go round? The winding number about q and its copies a period away.
bool encloses(const Unrolled& u,UV q,const Chart& c) {
    UV lo=u.q.front(),hi=lo;
    for (UV p:u.q) for (int k=0;k<2;++k) { lo[k]=std::min(lo[k],p[k]); hi[k]=std::max(hi[k],p[k]); }
    std::array<std::vector<double>,2> copies;
    for (int k=0;k<2;++k) {
        const double t=c.period(k);
        if (!(t>0)) { copies[k]={q[k]}; continue; }
        for (double x=q[k]+t*std::ceil((lo[k]-q[k])/t);x<=hi[k];x+=t) copies[k].push_back(x);
    }
    for (double x:copies[0]) for (double y:copies[1]) {
        int w=0; // crossings of the ray from (x, y) in the direction of the first coordinate
        for (std::size_t i=0;i<u.q.size();++i) {
            const UV &a=u.q[i],&b=u.q[(i+1)%u.q.size()];
            if ((a[1]<=y)==(b[1]<=y)) continue;
            const double side=(b[0]-a[0])*(y-a[1])-(x-a[0])*(b[1]-a[1]);
            if (b[1]>a[1]?side>0:side<0) w+=b[1]>a[1]?1:-1;
        }
        if (w) return true;
    }
    return false;
}

// The faces an edge belongs to: along it and against it.
std::vector<std::array<int,2>> faces_of(const Hull& r) {
    std::vector<std::array<int,2>> at(r.edges.size(),{-1,-1});
    for (std::size_t f=0;f<r.faces.size();++f) for (auto& l:r.faces[f].loops) for (int id:l) at[index(id)][id>0?0:1]=int(f);
    return at;
}

[[noreturn]] void refuse(const char* why) { throw Unsupported(std::string("closing an opening: ")+why); }

// The closing faces on one surface, from the loops on it.
std::vector<Face> close_on(const Hull& r,const Face& beside,std::vector<Unrolled> loops,const Chart& c) {
    std::vector<Face> out;
    std::vector<std::size_t> around,outer,inner;
    for (std::size_t i=0;i<loops.size();++i) (!loops[i].closed()?around:loops[i].area>0?outer:inner).push_back(i);
    if (!around.empty()) {
        // Two loops that go round the other way bound a band: on a torus always, on a cylinder or cone if each lies on the left
        // of the other.
        if (around.size()!=2 || !outer.empty() || !inner.empty())
            refuse("it goes round the surface beside it, which does not close it by itself");
        const auto *a=&loops[around[0]],*b=&loops[around[1]];
        if (a->turns[0]+b->turns[0] || a->turns[1]+b->turns[1]) refuse("its two loops go round the surface beside it in the same sense");
        if (beside.d.kind!=Surface::torus) {
            if (a->turns[0]<0) std::swap(a,b);
            auto extreme=[](const Unrolled& u,bool top) {
                double v=u.q.front()[1];
                for (UV q:u.q) v=top?std::max(v,q[1]):std::min(v,q[1]);
                return v;
            };
            if (!(extreme(*a,true)<extreme(*b,false))) refuse("the surface beside it does not reach from one of its loops to the other");
        }
        out.push_back({beside.d,beside.sense,{a->loop,b->loop}});
        return out;
    }
    // Discs, each with the holes that lie in it: a hole belongs to the smallest disc around it.
    std::stable_sort(outer.begin(),outer.end(),[&](std::size_t i,std::size_t j) { return loops[i].area<loops[j].area; });
    std::vector<std::vector<std::size_t>> holes(outer.size());
    if (outer.empty() && beside.d.kind==Surface::torus) { // the whole torus but for the discs inside these loops
        Face v{beside.d,beside.sense,{}};
        for (std::size_t i:inner) v.loops.push_back(loops[i].loop);
        out.push_back(std::move(v));
        return out;
    }
    for (std::size_t i:inner) {
        std::size_t j=0;
        while (j<outer.size() && !encloses(loops[outer[j]],loops[i].q.front(),c)) ++j;
        if (j==outer.size()) refuse("it is the outer boundary of a face beside it, whose surface goes on without closing it");
        holes[j].push_back(i);
    }
    for (std::size_t j=0;j<outer.size();++j) {
        for (std::size_t i=0;i<j;++i) if (encloses(loops[outer[j]],loops[outer[i]].q.front(),c)) {
            bool apart=false;
            for (std::size_t h:holes[j]) apart=apart || encloses(loops[h],loops[outer[i]].q.front(),c);
            if (!apart) refuse("one opening lies inside another");
        }
        Face v{beside.d,beside.sense,{loops[outer[j]].loop}};
        for (std::size_t h:holes[j]) v.loops.push_back(loops[h].loop);
        out.push_back(std::move(v));
    }
    return out;
}

// Boxes around the pieces of a face: of the rational patches that carry it, or of the rectangle around a planar face.
std::vector<box_tree::Box> boxes_of(const Hull& r,const Face& v) {
    if (v.d.kind==Surface::plane) {
        const P z=unit_of(v.d.z),x=unit_of(cross(std::abs(z.x)<.9?P{1,0,0}:P{0,1,0},z)),y=cross(z,x);
        double a0=1e300,a1=-1e300,b0=1e300,b1=-1e300;
        for (auto& l:v.loops) for (int id:l) for (P p:r.edges[index(id)].k.p) {
            const P e=p-v.d.o;
            a0=std::min(a0,dot(e,x)); a1=std::max(a1,dot(e,x)); b0=std::min(b0,dot(e,y)); b1=std::max(b1,dot(e,y));
        }
        auto at=[&](double a,double b) { return v.d.o+x*a+y*b; };
        free11::Patch l;
        l.gu=l.gv=1; l.ku=l.kv={0,0,1,1};
        l.p={{at(a0,b0),at(a0,b1)},{at(a1,b0),at(a1,b1)}};
        l.w={{1,1},{1,1}};
        return patches::patch_boxes(l);
    }
    std::vector<box_tree::Box> out;
    for (auto& f:rolling_ball::solid(hull_of(r,{v},nullptr)).fields) for (auto& d:patches::patch_boxes(f.patch)) out.push_back(d);
    return out;
}
}

double distance_from(P q,const Surface& d) {
    if (d.kind==Surface::spline) return 0;
    const P e=q-d.o;
    if (d.kind==Surface::sphere) return std::abs(norm(e)-d.r);
    const P z=unit_of(d.z);
    const double h=dot(e,z),rho=norm(e-z*h);
    switch (d.kind) {
    case Surface::plane: return std::abs(h);
    case Surface::cylinder: return std::abs(rho-d.r);
    case Surface::torus: return std::abs(dmath::hypot(rho-d.R,h)-d.r);
    default: {
        const double c=dmath::cos(d.angle),s=dmath::sin(d.angle);
        return std::min(std::abs((rho-d.r)*c-h*s),std::abs((rho+d.r)*c+h*s)); // either line of the section through the axis
    }
    }
}

std::vector<Face> closing_faces(const Hull& r,const std::vector<char>& chosen) {
    const auto at=faces_of(r);
    const double tol=1e-9*std::max(1.,r.size());
    std::vector<int> after(2*r.edges.size()+1,0);
    auto place=[&](int id) { return std::size_t(id+int(r.edges.size())); };
    for (auto& f:r.faces) for (auto& l:f.loops) for (std::size_t i=0;i<l.size();++i) after[place(l[i])]=l[(i+1)%l.size()];
    auto across=[&](int id) { return at[index(id)][id>0?1:0]; }; // the face on the other side
    struct Opening { std::vector<int> loop; int beside; };
    std::vector<Opening> openings;
    std::vector<char> done(after.size(),0);
    for (std::size_t f=0;f<r.faces.size();++f) if (chosen[f]) for (auto& l:r.faces[f].loops) for (int id:l) {
        if (across(id)<0) refuse("an edge without a second face");
        if (chosen[std::size_t(across(id))] || done[place(id)]) continue;
        Opening o{{},across(id)};
        const Face& b=r.faces[std::size_t(o.beside)];
        for (int x=id;!done[place(x)];) {
            done[place(x)]=1;
            o.loop.push_back(x);
            const Face& w=r.faces[std::size_t(across(x))];
            const P q=r.edges[index(x)].k(.5);
            if (!same_carrier(b.d,w.d,tol) || !(dot(outward(b,q),outward(w,q))>0)) refuse("the faces around it lie on different surfaces");
            x=after[place(x)];
            while (chosen[std::size_t(across(x))]) x=after[place(-x)];
        }
        if (b.d.kind==Surface::spline) refuse("the surface beside it is a free form, which ends at its patch");
        if (b.d.kind==Surface::torus && !(b.d.R>b.d.r)) refuse("the torus beside it meets its own axis");
        openings.push_back(std::move(o));
    }
    if (openings.empty()) refuse("the chosen faces touch no other face");
    std::vector<Face> out;
    std::vector<char> used(openings.size(),0);
    for (std::size_t i=0;i<openings.size();++i) {
        if (used[i]) continue;
        const Face& b=r.faces[std::size_t(openings[i].beside)];
        // A point of the face beside the opening, just to the right of the loop: no closing face reaches it.
        const int id=openings[i].loop.front();
        const auto [m,t]=r.edges[index(id)].k.touch(.5);
        const P away=m+unit_of(cross(t*(id>0?1.:-1.),outward(b,m)))*(1e-4*norm(m-r.edges[index(id)].k(0)));
        const Chart c(b,away);
        std::vector<Unrolled> loops;
        for (std::size_t j=i;j<openings.size();++j) {
            const Face& w=r.faces[std::size_t(openings[j].beside)];
            if (used[j] || !same_carrier(b.d,w.d,tol)) continue;
            const P q=r.edges[index(openings[j].loop.front())].k(.5);
            if (!(dot(outward(b,q),outward(w,q))>0)) continue;
            used[j]=1;
            loops.push_back(unroll(r,openings[j].loop,c));
        }
        auto faces=close_on(r,b,std::move(loops),c);
        // Other free faces on this surface: an edge of theirs inside a closing face would be a part of the solid in the opening.
        for (auto& v:faces) if (v.loops.size()==1 || unroll(r,v.loops.front(),c).closed()) {
            std::vector<Unrolled> own;
            for (auto& l:v.loops) own.push_back(unroll(r,l,c));
            for (std::size_t f=0;f<r.faces.size();++f) if (!chosen[f] && same_carrier(b.d,r.faces[f].d,tol))
                for (auto& l:r.faces[f].loops) for (int e:l) {
                    if (chosen[std::size_t(across(e))]) continue;
                    const UV q=c.at(r.edges[index(e)].k(.5));
                    int in=0;
                    for (auto& u:own) in+=encloses(u,q,c)?(u.area>0?1:-1):0;
                    if (own.front().area<0) ++in;
                    if (in>0) refuse("another part of the solid lies in it");
                }
        }
        for (auto& v:faces) out.push_back(std::move(v));
    }
    return out;
}

void require_clear(const Hull& r,const std::vector<char>& chosen,const std::vector<Face>& closing) {
    const double size=std::max(1.,r.size()),tol=1e-9*size;
    // No point of the box lies on the surface: the distance to it changes at most as fast as the point moves.
    auto off=[&](const box_tree::Box& b,const Surface& d) { return distance_from((b.lo+b.hi)/2,d)>norm(b.hi-b.lo)/2+tol; };
    std::vector<box_tree::Tree> trees;
    for (auto& v:closing) trees.emplace_back(boxes_of(r,v));
    for (std::size_t f=0;f<r.faces.size();++f) {
        const Face& w=r.faces[f];
        if (chosen[f]) continue;
        std::vector<box_tree::Box> boxes;
        for (std::size_t i=0;i<closing.size();++i) {
            if (same_carrier(closing[i].d,w.d,tol)) continue; // closing_faces has looked at those
            if (boxes.empty()) boxes=boxes_of(r,w);
            for (auto& a:boxes) if (!off(a,closing[i].d)) for (std::size_t j:trees[i].all(a,tol)) if (!off(trees[i].box(j),w.d))
                refuse("no proof that another face of the solid stays out of it");
        }
    }
}
}
