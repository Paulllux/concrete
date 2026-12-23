// Loose faces sewn into shells with a tolerance (see boolean/sewing.h; definition and sources in proeven/kern/literatuur/sewing.md).
//
// 1. The faces in the order of their numbers, without edges of no length, faces without area and faces given twice.
// 2. Edges find their partner, nearest first; what has two possible partners is refused, what would close a hole stays free.
// 3. An edge without a partner is cut where a corner of a face that runs along it lies inside it, and its pieces find theirs.
// 4. A vertex is the point on all surfaces around it, a shared edge the curve on both of its surfaces.
// 5. The faces get a common outside per shell.
#include "boolean/sewing.h"
#include "blend/carriers.h"
#include "blend/rolling_ball_chart.h"
#include "core/types.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace wkern::sewing {
namespace {
using rolling_ball::Condition;
using rolling_ball::Hull;
using rolling_ball::Piece;
using rolling_ball::Surface;
using rolling_ball::closest;
using rolling_ball::distance;
using rolling_ball::meet;
using rolling_ball::plane_through;
using nurbs::Curve;
using free11::P;
using free11::dot;
using free11::cross;
using free11::norm;
constexpr double smooth=1e-6;  // sine of the angle between the normals of tangent neighbours
constexpr int samples=16;      // points at which two edges are compared, per edge and at least per cell of its knots

std::string number(double x) { char b[40]; std::snprintf(b,sizeof b,"%.3g",x); return b; }
std::string place(P at) { char b[96]; std::snprintf(b,sizeof b," at (%.6g, %.6g, %.6g)",at.x,at.y,at.z); return b; }

// ---------------------------------------------------------------- the numbers of a face, for an order that does not depend on
// how the faces are given
std::vector<double> numbers(const Piece& f) {
    std::vector<double> v{double(f.d.kind),f.d.r,f.d.R,f.d.angle,double(f.sense)};
    auto point=[&](P p) { v.push_back(p.x); v.push_back(p.y); v.push_back(p.z); };
    if (f.d.kind==Surface::spline) {
        for (auto& row:f.d.patch.p) for (P p:row) point(p);
        for (auto& row:f.d.patch.w) v.insert(v.end(),row.begin(),row.end());
        v.insert(v.end(),f.d.patch.ku.begin(),f.d.patch.ku.end());
        v.insert(v.end(),f.d.patch.kv.begin(),f.d.patch.kv.end());
    } else { point(f.d.o); point(f.d.z); }
    for (auto& l:f.loops) {
        v.push_back(double(l.size()));
        for (auto& k:l) { for (P p:k.p) point(p); v.insert(v.end(),k.w.begin(),k.w.end()); }
    }
    return v;
}

// ---------------------------------------------------------------- curves
std::vector<P> points_of(const Curve& k) {
    int cells=0;
    for (std::size_t i=1;i<k.k.size();++i) cells+=k.k[i]>k.k[i-1];
    const int n=std::max(samples,4*cells);
    std::vector<P> q;
    for (int i=0;i<=n;++i) q.push_back(k(double(i)/n));
    return q;
}
// The parameter of the point of the curve nearest to p, and its distance: golden section around every sample that is nearer than its
// neighbours.
std::pair<double,double> search(const Curve& k,P p,double t,double least) {
    const auto q=points_of(k);
    const int n=int(q.size())-1;
    auto d=[&](int i) { return norm(q[std::size_t(i)]-p); };
    auto take=[&](double x,double dx) { if (dx<least) { least=dx; t=x; } };
    constexpr double golden=0.6180339887498949;
    for (int at=0;at<=n;++at) {
        if ((at>0 && d(at-1)<d(at)) || (at<n && d(at+1)<d(at))) continue;
        double a=std::max(0,at-1)/double(n),b=std::min(n,at+1)/double(n);
        for (int i=0;i<50;++i) {
            const double x=b-golden*(b-a),y=a+golden*(b-a),dx=norm(k(x)-p),dy=norm(k(y)-p);
            take(x,dx); take(y,dy);
            (dx<dy?b:a)=dx<dy?y:x;
        }
    }
    return {t,least};
}
double distance_to(const Curve& k,P p) {
    const double t=closest(k,p),least=norm(k(t)-p);
    return least<=1e-12*(1+norm(p))?least:search(k,p,t,least).second;
}
// The nearest point by closest(), where that is one: at a sharp turn its Newton steps can end further away than where they began, and on a
// closed curve they stop at the begin when the nearest point lies just before it.
double nearest(const Curve& k,P p) {
    const double t=closest(k,p);
    const auto [x,d]=k.touch(t);
    const double least=norm(x-p);
    const bool foot=std::abs(dot(x-p,d))<=1e-9*norm(d)*(1+norm(p)),end=(t<=0 || t>=1) && norm(k.p.front()-k.p.back())>1e-9*(1+norm(p));
    if (foot || end) {
        const auto q=points_of(k);
        if (std::none_of(q.begin(),q.end(),[&](P y) { return norm(y-p)<least-1e-12*(1+norm(p)); })) return t;
    }
    return search(k,p,t,least).first;
}
// The largest distance from the points q to the curve k; above `stop` the value only says that.
double away(const std::vector<P>& q,const Curve& k,double stop=1e300) {
    double worst=0;
    for (P p:q) { worst=std::max(worst,distance_to(k,p)); if (worst>stop) break; }
    return worst;
}
// Do two curves that lie on each other run the same way? Over their whole length: at a corner one point says nothing.
bool same_way(const Curve& a,const Curve& b) {
    double sum=0;
    for (int i=1;i<16;++i) {
        const auto [x,t]=a.touch(i/16.);
        const P s=b.touch(nearest(b,x)).second;
        const double l=norm(t)*norm(s);
        if (l>0) sum+=dot(t,s)/l;
    }
    return sum>0;
}
double extent(const std::vector<P>& q) {
    double d=0;
    for (std::size_t i=0;i<q.size();++i) for (std::size_t j=i+1;j<q.size();++j) d=std::max(d,norm(q[i]-q[j]));
    return d;
}

// One side of an edge: a curve in the loop of one face, in the direction of that loop.
struct Side {
    std::size_t face=0,loop=0;
    Curve k;
    std::vector<P> q;       // points along it
    P lo,hi;
    double extent=0;        // the largest distance between two of its points
    int a=0,b=0;            // corners where it begins and ends
    int partner=-1;
    bool along=false;       // the partner runs the same way
    double gap=0;           // distance to the partner
    std::size_t at=0;       // its place in the loop
    int whole=-1;           // the edge it was cut from, and where
    double t0=0,t1=1;
    bool gone=false;        // cut to nothing: both ends became one vertex
    Side(std::size_t f,std::size_t l,std::size_t i,Curve c):face(f),loop(l),k(std::move(c)),q(points_of(k)),extent(sewing::extent(q)),at(i) {
        lo=hi=q.front();
        for (P p:q) { lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
                      hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)}; }
    }
    P begin() const { return k.p.front(); }
    P end() const { return k.p.back(); }
};
bool near(const Side& a,const Side& b,double d) {
    return a.lo.x-d<=b.hi.x && b.lo.x-d<=a.hi.x && a.lo.y-d<=b.hi.y && b.lo.y-d<=a.hi.y && a.lo.z-d<=b.hi.z && b.lo.z-d<=a.hi.z;
}

struct Sets { // disjoint sets, each named by its lowest member
    std::vector<int> up;
    int root(int i) { while (up[std::size_t(i)]!=i) i=up[std::size_t(i)]=up[std::size_t(up[std::size_t(i)])]; return i; }
    int add() { up.push_back(int(up.size())); return up.back(); }
    void join(int a,int b) { a=root(a); b=root(b); up[std::size_t(std::max(a,b))]=std::min(a,b); }
};

struct Pair {
    double d=0;
    int i=0,j=0;
    bool along=false;
    enum { unknown,possible,impossible } state=unknown; // do their surfaces have a curve in common there?
    std::string reason={};
};

class Sewing {
public:
    Sewing(const std::vector<Piece>& given,double tolerance):tol_(tolerance),input_(given.size()) {
        std::iota(input_.begin(),input_.end(),0);
        std::vector<std::vector<double>> key;
        for (auto& f:given) key.push_back(numbers(f));
        std::stable_sort(input_.begin(),input_.end(),[&](int a,int b) { return key[std::size_t(a)]<key[std::size_t(b)]; });
        P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
        for (int i:input_) {
            faces_.push_back(given[std::size_t(i)]);
            for (auto& l:faces_.back().loops) for (auto& k:l) for (P p:k.p) {
                lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
                hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
            }
        }
        size_=std::max(1.,norm(hi-lo));
        bound_=1e-9*size_;
        close_=std::min(bound_,.1*nurbs::Solid::resolution);
        gone_.assign(faces_.size(),0);
        for (auto& f:faces_) if (auto e=rolling_ball::plane_of(f.d,bound_)) f.d=std::move(*e);
    }
    Sewn result() {
        drop_points();
        make_sides();
        leave_out();
        find_seams();
        find_pairs();
        for (double level=bound_;;level=std::min(10*level,std::max(tol_,bound_))) {
            match(level);
            if (cut(level)) { find_pairs(); match(level); }
            if (level>=tol_) break;
        }
        for (auto& p:pairs_) if (p.state==Pair::impossible && lonely(p.i) && lonely(p.j))
            out_.apart.push_back({input_[side(p.i).face],input_[side(p.j).face],p.d,p.reason});
        rejoin();
        simple_boundaries();
        place_vertices();
        make_edges();
        shells();
        return std::move(out_);
    }

private:
    std::string face(std::size_t f) const { return "face "+std::to_string(input_[f]); }
    std::string faces(int i,int j) const { return face(side(i).face)+" and "+face(side(j).face); }
    [[noreturn]] void refuse(const std::string& what,P at) const { throw Unsupported("sewing: "+what+place(at)); }
    Side& side(int i) { return sides_[std::size_t(i)]; }
    const Side& side(int i) const { return sides_[std::size_t(i)]; }
    const Surface& carrier(std::size_t f) const { return faces_[f].d; }
    P normal(std::size_t f,P q) const { P n; carrier(f).foot(q,n,q); return n; }

    // ---- 1. the faces
    // Edges of no length are points (the pole of a sphere, the apex of a cone).
    void drop_points() {
        for (std::size_t f=0;f<faces_.size();++f) {
            auto& loops=faces_[f].loops;
            for (auto& l:loops) {
                l.erase(std::remove_if(l.begin(),l.end(),[&](const Curve& k) { return extent(points_of(k))<=bound_; }),l.end());
                for (std::size_t i=0;i<l.size();++i) {
                    const P a=l[i].p.back(),b=l[(i+1)%l.size()].p.front();
                    if (!(norm(b-a)<=std::max(tol_,bound_))) refuse("a loop of "+face(f)+" does not close by "+number(norm(b-a)),a);
                }
            }
            loops.erase(std::remove_if(loops.begin(),loops.end(),[](const nurbs::Loop& l) { return l.empty(); }),loops.end());
        }
    }
    void make_sides() {
        sides_.clear();
        corner_=Sets{};
        for (std::size_t f=0;f<faces_.size();++f) if (!gone_[f]) for (std::size_t l=0;l<faces_[f].loops.size();++l) {
            const auto& loop=faces_[f].loops[l];
            const int first=int(corner_.up.size());
            for (std::size_t i=0;i<loop.size();++i) corner_.add();
            for (std::size_t i=0;i<loop.size();++i) {
                sides_.emplace_back(f,l,i,loop[i]);
                sides_.back().a=first+int(i); sides_.back().b=first+int((i+1)%loop.size());
            }
        }
    }
    bool lonely(int i) const { return side(i).partner<0 && !side(i).gone; }
    // A closed edge begins and ends in one corner, also when that is so because its face has a seam there.
    bool closed(const Side& s) { return corner_.root(s.a)==corner_.root(s.b); }
    // Pairs of sides whose boxes come within the tolerance, with i < j.
    template<class F> void for_pairs(F f) {
        std::vector<int> order(sides_.size());
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b) { return side(a).lo.x<side(b).lo.x; });
        const double d=std::max(tol_,bound_);
        for (std::size_t x=0;x<order.size();++x) for (std::size_t y=x+1;y<order.size();++y) {
            const int i=std::min(order[x],order[y]),j=std::max(order[x],order[y]);
            if (side(order[y]).lo.x-d>side(order[x]).hi.x) break;
            if (near(side(i),side(j),d)) f(i,j);
        }
    }
    // The distance between two sides, and whether they run the same way. Nothing when it is more than d.
    std::optional<Pair> compare(int i,int j,double d) {
        const auto &a=side(i),&b=side(j);
        if (closed(a)!=closed(b)) return std::nullopt;
        Pair p{0,i,j};
        if (closed(a)) {
            p.along=same_way(a.k,b.k);
        } else {
            const double along=std::max(norm(a.begin()-b.begin()),norm(a.end()-b.end()));
            const double against=std::max(norm(a.begin()-b.end()),norm(a.end()-b.begin()));
            p.along=along<against;
            p.d=std::min(along,against);
            if (p.d>d) return std::nullopt;
        }
        p.d=std::max(p.d,away(a.q,b.k,d));
        if (p.d<=d) p.d=std::max(p.d,away(b.q,a.k,d));
        return p.d<=d?std::optional<Pair>(p):std::nullopt;
    }
    // Faces without area and faces given twice.
    void leave_out() {
        std::vector<std::vector<int>> of(faces_.size());
        for (std::size_t i=0;i<sides_.size();++i) of[sides_[i].face].push_back(int(i));
        const std::size_t before=out_.left_out.size();
        auto leave=[&](std::size_t f) { gone_[f]=1; out_.left_out.push_back(input_[f]); };
        for (std::size_t f=0;f<faces_.size();++f) {
            if (carrier(f).kind!=Surface::plane && carrier(f).kind!=Surface::cylinder && carrier(f).kind!=Surface::cone) continue;
            // Every side has its opposite in the face itself.
            if (std::all_of(of[f].begin(),of[f].end(),[&](int i) {
                    return std::any_of(of[f].begin(),of[f].end(),[&](int j) {
                        const auto p=i==j?std::nullopt:compare(i,j,bound_);
                        return p && !p->along;
                    });
                })) leave(f);
        }
        std::map<std::pair<std::size_t,std::size_t>,std::vector<Pair>> same;
        for_pairs([&](int i,int j) {
            const auto f=side(i).face,g=side(j).face;
            if (f!=g && of[f].size()==of[g].size()) if (const auto p=compare(i,j,bound_)) same[{f,g}].push_back(*p);
        });
        for (auto& [at,pairs]:same) {
            const auto [f,g]=at;
            if (gone_[f] || gone_[g] || pairs.size()!=of[f].size() || !same_surface(f,g)) continue;
            // The loops run with the face on their left seen from the side of `sense`.
            const P q=side(pairs.front().i).q[3];
            const bool alike=(faces_[f].sense==faces_[g].sense)==(dot(normal(f,q),normal(g,q))>0);
            if (std::all_of(pairs.begin(),pairs.end(),[&](const Pair& p) { return p.along==alike; })) leave(g);
        }
        if (out_.left_out.size()>before) make_sides();
        std::stable_sort(out_.left_out.begin(),out_.left_out.end());
    }
    // Two faces on one surface, as far as the bound tells.
    bool same_surface(std::size_t f,std::size_t g) const {
        const Surface &a=carrier(f),&b=carrier(g);
        if (a.kind==Surface::spline && b.kind==Surface::spline) return a.patch.p==b.patch.p && a.patch.w==b.patch.w && a.patch.ku==b.patch.ku && a.patch.kv==b.patch.kv;
        return rolling_ball::same_carrier(a,b,bound_);
    }

    // ---- 2. partners
    void find_seams() { // within a face, and first: what runs from seam to seam is a closed edge
        at_corner_.assign(corner_.up.size(),{});
        for (std::size_t i=0;i<sides_.size();++i) attach(int(i));
        for_pairs([&](int i,int j) {
            if (side(i).face!=side(j).face || side(i).loop!=side(j).loop || !lonely(i) || !lonely(j)) return;
            if (const auto p=compare(i,j,bound_);p && !p->along) take(*p);
        });
    }
    void find_pairs() { // the sides without a partner, nearest first
        pairs_.clear();
        for_pairs([&](int i,int j) {
            if (side(i).face==side(j).face || !lonely(i) || !lonely(j) || two_vertices(i,j)) return;
            const double half=.5*std::min(side(i).extent,side(j).extent);
            if (auto p=compare(i,j,std::max(bound_,std::min(tol_,half)))) pairs_.push_back(std::move(*p));
        });
        std::stable_sort(pairs_.begin(),pairs_.end(),[](const Pair& a,const Pair& b) {
            return std::tuple(a.d,a.i,a.j)<std::tuple(b.d,b.i,b.j);
        });
        with_.assign(sides_.size(),{});
        for (std::size_t p=0;p<pairs_.size();++p) for (int i:{pairs_[p].i,pairs_[p].j}) with_[std::size_t(i)].push_back(p);
    }
    bool can_sew(Pair& p) {
        if (!lonely(p.i) || !lonely(p.j)) return false;
        if (p.state==Pair::unknown) p.state=share_curve(p,p.reason)?Pair::possible:Pair::impossible;
        return p.state==Pair::possible && !closes_hole(p);
    }
    void match(double level) {
        const bool trace=environment_set("WKERN_SEW_TRACE");
        for (std::size_t n=0;n<pairs_.size() && pairs_[n].d<=level;++n) {
            const bool open=lonely(pairs_[n].i) && lonely(pairs_[n].j),taken=can_sew(pairs_[n]);
            const Pair p=pairs_[n];
            if (trace && open) std::fprintf(stderr,"%s and %s, %.6g apart%s: %s\n",text(p.i).c_str(),text(p.j).c_str(),p.d,place(side(p.i).k(.5)).c_str(),
                                            taken?"sewn":p.reason.empty()?"a hole":p.reason.c_str());
            if (!taken) continue;
            const double close=2*std::max(p.d,bound_);
            for (int e:{p.i,p.j}) for (std::size_t o:with_[std::size_t(e)]) {
                if (o==n || !(pairs_[o].d<close) || !can_sew(pairs_[o])) continue;
                const int other=pairs_[o].i==e?pairs_[o].j:pairs_[o].i,own=p.i==e?p.j:p.i;
                refuse("an edge of "+face(side(e).face)+" lies "+number(p.d)+" from one of "+face(side(own).face)+" and "+
                       number(pairs_[o].d)+" from one of "+face(side(other).face)+"; which of them belongs to it is undecided",side(e).k(.5));
            }
            take(p);
            for (std::size_t i=0;i<sides_.size();++i) // a piece between two cuts that became one vertex
                if (lonely(int(i)) && collapsible(sides_[i]) && closed(sides_[i])) sides_[i].gone=true;
        }
    }
    std::string text(int i) const { return "edge "+std::to_string(side(i).at)+" of "+face(side(i).face); }
    // An edge given never shrinks to nothing; a small piece of one that was cut here may.
    bool collapsible(const Side& s) const { return s.whole>=0 && s.extent<=.5*extent(points_of(wholes_[std::size_t(s.whole)])); }

    // ---- 3. edges divided differently
    bool cut(double level) {
        std::vector<std::vector<double>> at(sides_.size());
        auto corner_on=[&](const Side& e,const Side& g,bool begin) -> std::optional<double> {
            const P v=begin?g.begin():g.end();
            const int c=corner_.root(begin?g.a:g.b); // an end of e, also where the file leaves a gap between two edges of a loop
            if (c==corner_.root(e.a) || c==corner_.root(e.b)) return std::nullopt;
            if (norm(v-e.begin())<=2*level || norm(v-e.end())<=2*level || !(g.extent>2*level)) return std::nullopt;
            const double t=nearest(e.k,v);
            if (!(t>0 && t<1) || !(norm(e.k(t)-v)<=level)) return std::nullopt;
            // From that corner on the two run along each other, up to the end of the one that ends first.
            if (away(g.q,e.k,level)<=level) return t;
            if (closed(e) && !held(int(&e-sides_.data()))) return std::nullopt; // ends nowhere
            for (P end:{e.begin(),e.end()}) {
                const double s=nearest(g.k,end);
                if (!(norm(g.k(s)-end)<=level) || !(norm(end-v)>2*level)) continue;
                std::vector<P> between;
                const double from=begin?0.:1.;
                for (int i=0;i<=samples;++i) between.push_back(g.k(from+(s-from)*i/samples));
                if (away(between,e.k,level)<=level) return t;
            }
            return std::nullopt;
        };
        bool any=false;
        for_pairs([&](int i,int j) {
            if (side(i).face==side(j).face || !lonely(i) || !lonely(j)) return;
            const auto& w=with_[std::size_t(i)]; // partners as they are: a corner of the one is the end of the other
            if (std::any_of(w.begin(),w.end(),[&](std::size_t p) { return pairs_[p].i==j || pairs_[p].j==j; })) return;
            for (auto [e,g]:{std::pair{i,j},std::pair{j,i}}) for (bool begin:{true,false})
                if (const auto t=corner_on(side(e),side(g),begin)) { at[std::size_t(e)].push_back(*t); any=true; }
        });
        for (std::size_t i=0;i<at.size();++i) if (!at[i].empty()) divide(i,std::move(at[i]),2*level);
        return any;
    }
    // Side i cut at these parameters, those closer together than `apart` as one: it becomes the first piece.
    void divide(std::size_t i,std::vector<double> at,double apart) {
        const Side old=sides_[i];
        if (old.whole<0) wholes_.push_back(old.k);
        const int whole=old.whole<0?int(wholes_.size())-1:old.whole;
        std::stable_sort(at.begin(),at.end());
        std::vector<double> stop{0};
        for (double t:at) if (stop.size()==1 || norm(old.k(t)-old.k(stop.back()))>apart) stop.push_back(t);
        stop.push_back(1);
        int from=old.a;
        for (std::size_t n=0;n+1<stop.size();++n) {
            Side s(old.face,old.loop,old.at,rolling_ball::sub_edge(old.k,stop[n],stop[n+1]));
            s.whole=whole;
            s.t0=old.t0+(old.t1-old.t0)*stop[n]; s.t1=old.t0+(old.t1-old.t0)*stop[n+1];
            s.a=from;
            s.b=n+2==stop.size()?old.b:corner_.add();
            from=s.b;
            at_corner_.resize(corner_.up.size());
            if (n) { sides_.push_back(std::move(s)); attach(int(sides_.size())-1); }
            else { sides_[i]=std::move(s); at_corner_[std::size_t(corner_.root(sides_[i].b))].push_back(int(i)); }
        }
    }
    // The sides in the order of their loops again; pieces of one edge that both stayed free, with nothing attached between them, are
    // one edge again.
    void rejoin() {
        std::vector<int> order(sides_.size()),now(sides_.size(),-1),sides_at(corner_.up.size(),0);
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int i,int j) {
            const auto &a=side(i),&b=side(j);
            return std::tuple(a.face,a.loop,a.at,a.t0)<std::tuple(b.face,b.loop,b.at,b.t0);
        });
        for (auto& s:sides_) if (!s.gone) for (int c:{s.a,s.b}) ++sides_at[std::size_t(corner_.root(c))];
        std::vector<Side> kept;
        for (int i:order) {
            const auto& s=side(i);
            if (s.gone) continue;
            if (!kept.empty() && s.whole>=0 && kept.back().whole==s.whole && s.partner<0 && kept.back().partner<0 &&
                sides_at[std::size_t(corner_.root(s.a))]==2) {
                const Curve& k=wholes_[std::size_t(s.whole)];
                const auto& before=kept.back();
                Side one(s.face,s.loop,s.at,before.t0==0 && s.t1==1?k:rolling_ball::sub_edge(k,before.t0,s.t1));
                one.a=before.a; one.b=s.b; one.whole=s.whole; one.t0=before.t0; one.t1=s.t1;
                kept.back()=std::move(one);
            } else kept.push_back(s);
            now[std::size_t(i)]=int(kept.size())-1;
        }
        for (auto& s:kept) if (s.partner>=0) s.partner=now[std::size_t(s.partner)];
        sides_=std::move(kept);
    }

    // The boundary of a face touches itself nowhere but in its own vertices: a loop that runs over a corner of another loop leaves
    // a strip of no width, and the face no longer says on which side of it lies the inside.
    void simple_boundaries() {
        std::vector<std::vector<int>> of(faces_.size());
        for (std::size_t i=0;i<sides_.size();++i) {
            const int o=sides_[i].partner;
            if (o<0 || side(o).face!=sides_[i].face) of[sides_[i].face].push_back(int(i)); // not its seams
        }
        for (std::size_t f=0;f<faces_.size();++f) for (int c:of[f]) {
            const P v=side(c).begin();
            const int corner=corner_.root(side(c).a);
            for (int i:of[f]) {
                const auto& s=side(i);
                if (corner==corner_.root(s.a) || corner==corner_.root(s.b)) continue;
                if (v.x<s.lo.x-bound_ || v.y<s.lo.y-bound_ || v.z<s.lo.z-bound_ || v.x>s.hi.x+bound_ || v.y>s.hi.y+bound_ || v.z>s.hi.z+bound_) continue;
                if (norm(s.k(nearest(s.k,v))-v)<=bound_) refuse("the boundary of "+face(f)+" touches itself",v);
            }
        }
    }

    void attach(int i) { for (int c:{side(i).a,side(i).b}) at_corner_[std::size_t(corner_.root(c))].push_back(i); }
    void take(const Pair& p) {
        auto &a=side(p.i),&b=side(p.j);
        a.partner=p.j; b.partner=p.i;
        a.along=b.along=p.along;
        a.gap=b.gap=p.d;
        join(a.a,p.along?b.a:b.b);
        join(a.b,p.along?b.b:b.a);
    }
    void join(int a,int b) {
        a=corner_.root(a); b=corner_.root(b);
        if (a==b) return;
        corner_.join(a,b);
        auto &to=at_corner_[std::size_t(std::min(a,b))],&from=at_corner_[std::size_t(std::max(a,b))];
        to.insert(to.end(),from.begin(),from.end());
        from.clear();
    }
    // Would sewing this pair close a chain of free edges that stays within twice the gap from where it begins?
    bool closes_hole(const Pair& p) {
        const auto &a=side(p.i),&b=side(p.j);
        if (closed(a)) return false;
        const double reach=2*p.d;
        for (bool begin:{true,false}) {
            const P at=begin?a.begin():a.end();
            const int goal=corner_.root(begin==p.along?b.a:b.b);
            std::vector<int> open{corner_.root(begin?a.a:a.b)},seen=open;
            if (open.front()==goal) continue;
            while (!open.empty()) {
                const int c=open.back();
                open.pop_back();
                for (int e:at_corner_[std::size_t(c)]) {
                    const auto& s=side(e);
                    if (e==p.i || e==p.j || !lonely(e) || collapsible(s)) continue;
                    if (std::any_of(s.q.begin(),s.q.end(),[&](P q) { return norm(q-at)>reach; })) continue;
                    for (int x:{corner_.root(s.a),corner_.root(s.b)}) {
                        if (x==goal) return true;
                        if (std::find(seen.begin(),seen.end(),x)==seen.end()) { seen.push_back(x); open.push_back(x); }
                    }
                }
            }
        }
        return false;
    }

    // ---- 4. what the surfaces say
    // The direction across a curve at the point nearest to q, in the plane with normal n.
    static P across(const Curve& k,P n,P q) {
        const P t=k.touch(nearest(k,q)).second,c=cross(t,n);
        const double l=norm(c);
        return l>0?c/l:c;
    }
    // The difference of the normals of two surfaces along c, and how fast it changes there: nothing when the surfaces have the same
    // curvature across the edge, as far as the size of the shape makes that visible.
    struct Bend { double slope=0,rate=0; };
    std::optional<Bend> curvature(std::size_t f,std::size_t g,P q,P c) const {
        const double sign=dot(normal(f,q),normal(g,q))<0?-1:1,h=1e-6*size_;
        auto slope=[&](P x) { return dot(normal(g,x)*sign-normal(f,x),c); };
        const Bend b{slope(q),(slope(q+c*h)-slope(q-c*h))/(2*h)};
        return std::abs(b.rate)*size_>1e-3?std::optional<Bend>(b):std::nullopt;
    }
    bool tangent(const Side& s) const {
        const auto g=side(s.partner).face;
        return tangent(s,g);
    }
    // Do both surfaces have the same normal along the edge: there, or in the line beside it, within the tolerance, where they touch?
    bool tangent(const Side& s,std::size_t g) const {
        const auto f=s.face;
        auto parallel=[&](P q) { return norm(cross(normal(f,q),normal(g,q)))<=smooth; };
        for (int i:{1,2,3}) {
            const P q=s.k(i/4.);
            if (parallel(q)) continue;
            const P c=across(s.k,normal(f,q),q);
            const auto b=curvature(f,g,q,c);
            if (!b || !(std::abs(b->slope/b->rate)<=2*std::max(tol_,bound_))) return false;
            P x=q-c*(b->slope/b->rate);
            try {
                if (!meet({carrier(f),plane_through(q,s.k.touch(i/4.).second)},x,size_,{contact(s,g)})) return false;
                if (!parallel(x) || !(miss(f,g,x)<=close_)) return false;
            } catch (const Unsupported&) { return false; } // the search leaves the patch: no such line on it
        }
        return true;
    }
    // Does the difference in curvature of tangent neighbours say all along the edge where it lies?
    bool decided(const Side& s,std::size_t g) const {
        for (int i=0;i<=8;++i) {
            const P q=s.k(i/8.);
            if (!curvature(s.face,g,q,across(s.k,normal(s.face,q),q))) return false;
        }
        return true;
    }
    // What fixes a point across the edge between tangent neighbours: their contact, or else the edge the faces agree about, whose
    // ends move by da and db.
    Condition contact(const Side& s,std::size_t g,P da={},P db={}) const {
        return [this,&s,g,da,db,bend=decided(s,g)](P q,P& n) {
            const Curve& k=s.k;
            n=across(k,normal(s.face,q),q);
            if (bend) if (const auto b=curvature(s.face,g,q,n)) return b->slope/b->rate;
            const double t=nearest(k,q);
            return dot(q-k(t)-da*(1-t)-db*t,n);
        };
    }
    // The distance between two surfaces that are parallel near q.
    double miss(std::size_t f,std::size_t g,P q) const {
        P n,m;
        const double a=distance(carrier(f),q,n),b=distance(carrier(g),q,m);
        return std::abs(a-(dot(n,m)<0?-b:b));
    }
    double off(std::size_t f,std::size_t g,P q) const {
        P n;
        return std::max(std::abs(distance(carrier(f),q,n)),std::abs(distance(carrier(g),q,n)));
    }
    double off(std::size_t f,std::size_t g,const std::vector<P>& q) const {
        double w=0;
        for (P p:q) w=std::max(w,off(f,g,p));
        return w;
    }
    // Do the two surfaces have a curve in common near both edges?
    bool share_curve(const Pair& p,std::string& reason) const {
        const auto &a=side(p.i),&b=side(p.j);
        const auto f=a.face,g=b.face;
        if (p.d<=bound_ && std::min(off(f,g,a.q),off(f,g,b.q))<=bound_) return true;
        const bool touching=tangent(a,g),on_one=touching && same_surface(f,g);
        for (int i=1;i<8;++i) {
            const auto [q,t]=a.k.touch(i/8.);
            const P m=b.k(nearest(b.k,q));
            P x=(q+m)*.5;
            std::vector<Condition> also;
            if (touching) {
                if (p.d>bound_ && !on_one && !decided(a,g)) {
                    reason="the surfaces go on into each other, so they do not say where between the two edges the shared one lies";
                    return false;
                }
                also.push_back(contact(a,g));
            }
            const bool found=meet({carrier(f),carrier(g),plane_through(q,t)},x,size_,also);
            const double reach=std::max(tol_,bound_)*(1+1e-9)+bound_;
            if (!found || norm(x-q)>2*reach || norm(b.k(nearest(b.k,x))-x)>reach || norm(a.k(nearest(a.k,x))-x)>reach) {
                reason=touching?"the surfaces are tangent there but miss each other by "+number(miss(f,g,(q+m)*.5))
                               :"the surfaces do not meet within the tolerance of both edges";
                return false;
            }
        }
        return true;
    }
    // The point of every corner.
    void place_vertices() {
        point_.assign(corner_.up.size(),P{});
        std::vector<std::vector<std::pair<int,bool>>> ends(corner_.up.size()); // side, begin
        for (std::size_t i=0;i<sides_.size();++i) {
            ends[std::size_t(corner_.root(sides_[i].a))].push_back({int(i),true});
            ends[std::size_t(corner_.root(sides_[i].b))].push_back({int(i),false});
        }
        held_.assign(sides_.size(),0);
        for (auto& at:ends) for (auto [i,begin]:at) if (closed(side(i))) for (auto [j,first]:at) held_[std::size_t(i)]=std::max(held_[std::size_t(i)],holds(j,i));
        for (std::size_t c=0;c<ends.size();++c) if (!ends[c].empty()) point_[c]=vertex(ends[c]);
    }
    bool is_seam(const Side& s) const { return s.partner>=0 && side(s.partner).face==s.face; }
    // How firmly side j keeps the vertex of the closed side i, in which it ends, in its place: not (0), as a seam (1), as another edge (2).
    int holds(int j,int i) {
        if (side(j).face!=side(i).face || side(j).loop!=side(i).loop || closed(side(j))) return 0;
        return is_seam(side(j))?1:2;
    }
    // A closed edge of which both copies have other edges in their vertex, at two places: that are two vertices, where it is cut.
    bool two_vertices(int i,int j) {
        return closed(side(i)) && closed(side(j)) && norm(side(i).begin()-side(j).begin())>2*std::max(tol_,bound_) && held(i) && held(j);
    }
    // Do other edges end in the vertex of closed side e? Otherwise it is only where its curve happens to begin.
    bool held(int e) {
        const auto& at=at_corner_[std::size_t(corner_.root(side(e).a))];
        return std::any_of(at.begin(),at.end(),[&](int o) { return !side(o).gone && holds(o,e)==2; });
    }
    // Where a closed edge begins is a matter of its copy: a circle may start anywhere. So the vertices of the two copies are not two
    // measurements of one point: that of the copy that leads stays. It leads when other edges end in its vertex, before one where only
    // a seam ends, before one with nothing; of equals their places decide, not the order of the faces.
    int leading(int i) const {
        const auto rank=[&](int e) { const P q=side(e).begin(); return std::tuple(-held_[std::size_t(e)],q.x,q.y,q.z,e); };
        return std::min(rank(i),rank(side(i).partner))==rank(i)?i:side(i).partner;
    }
    P vertex(const std::vector<std::pair<int,bool>>& ends) {
        std::vector<P> given;
        std::vector<std::size_t> around;
        std::optional<std::size_t> leader; // the face whose closed edge leads
        for (auto [i,begin]:ends) {
            if (std::find(around.begin(),around.end(),side(i).face)==around.end()) around.push_back(side(i).face);
            if (!leader && side(i).partner>=0 && !is_seam(side(i)) && closed(side(i))) leader=side(leading(i)).face;
        }
        for (auto [i,begin]:ends) {
            const P q=begin?side(i).begin():side(i).end();
            if (!leader || side(i).face==*leader) given.push_back(q);
        }
        auto miss=[&](P q) { double w=0; for (auto f:around) { P n; w=std::max(w,std::abs(distance(carrier(f),q,n))); } return w; };
        auto less=[](P a,P b) { return std::array{a.x,a.y,a.z}<std::array{b.x,b.y,b.z}; };
        P best=given.front();
        double least=1e300,spread=0;
        for (P q:given) {
            const double m=miss(q);
            if (m<least || (m==least && less(q,best))) { least=m; best=q; }
            for (P r:given) spread=std::max(spread,norm(q-r));
        }
        if (spread<=bound_ && least<=close_) return best;
        std::vector<Surface> on;
        for (auto f:around) on.push_back(carrier(f));
        std::vector<Condition> also;
        std::optional<int> shared;
        for (auto [i,begin]:ends) if (side(i).partner>=0) {
            if (!shared || (is_seam(side(*shared)) && !is_seam(side(i)))) shared=i; // a seam runs across the edge
            // The seam of the copy that follows begins elsewhere on the edge: it says nothing about this place.
            if (leader && is_seam(side(i)) && side(i).face!=*leader) continue;
            const int lead=closed(side(i))?leading(i):std::min(i,side(i).partner);
            if (i==lead && tangent(side(i))) also.push_back(contact(side(i),side(side(i).partner).face));
        }
        P middle{};
        for (P q:given) middle=middle+q;
        middle=middle/double(given.size());
        if (!shared) return on.size()==1?foot(on.front(),middle):best;
        P x=best;
        const double reach=2*std::max(tol_,spread)+bound_;
        // More than three surfaces only meet in one point when they were made to: no further apart than the solid takes for one.
        const double one=std::min(bound_,.5*nurbs::Solid::resolution);
        if (!determined(on,also,x) || !meet(on,x,size_,also) || miss(x)>one || norm(x-best)>reach) {
            // The surfaces leave the place along the edge open.
            x=best;
            if (!determined(on,also,x)) {
                const auto& k=side(*shared).k;
                on.push_back(plane_through(middle,k.touch(nearest(k,middle)).second));
                if (meet(on,x,size_,also) && miss(x)<=one && norm(x-best)<=reach) return x;
            }
            x=best;
            const double missing=closest_miss(on,x);
            if (missing<=one && norm(x-best)<=reach) return x;
            refuse("the surfaces around a vertex ("+names(around)+") miss each other by "+number(missing),best);
        }
        return x;
    }
    std::string names(std::vector<std::size_t> f) const {
        std::string s;
        for (std::size_t i=0;i<f.size();++i) s+=(i?i+1<f.size()?", ":" and ":"faces ")+std::to_string(input_[f[i]]);
        return s;
    }
    static P foot(const Surface& d,P q) { P n; return d.foot(q,n,q); }
    static bool determined(const std::vector<Surface>& on,const std::vector<Condition>& also,P q) {
        std::vector<P> m;
        for (auto& s:on) { P n; distance(s,q,n); m.push_back(n); }
        for (auto& c:also) { P n; c(q,n); m.push_back(n); }
        for (std::size_t i=0;i<m.size();++i) for (std::size_t j=i+1;j<m.size();++j) for (std::size_t k=j+1;k<m.size();++k)
            if (std::abs(dot(m[i],cross(m[j],m[k])))>smooth) return true;
        return false;
    }
    // How far the surfaces stay from the point nearest to all of them.
    double closest_miss(const std::vector<Surface>& on,P& x) const {
        meet(on,x,size_);
        double w=0;
        for (auto& s:on) { P n; w=std::max(w,std::abs(distance(s,x,n))); }
        return w;
    }

    void make_edges() {
        edge_.assign(sides_.size(),0);
        for (std::size_t i=0;i<sides_.size();++i) {
            auto& s=sides_[i];
            const P a=point_[std::size_t(corner_.root(s.a))],b=point_[std::size_t(corner_.root(s.b))];
            if (s.partner>=0 && s.partner<int(i)) {
                edge_[i]=s.along?edge_[std::size_t(s.partner)]:-edge_[std::size_t(s.partner)];
                continue;
            }
            edges_.push_back({corner_.root(s.a),corner_.root(s.b),s.partner>=0?shared_edge(s,a,b):free_edge(s,a,b)});
            edge_[i]=int(edges_.size());
        }
    }
    static Curve between(Curve k,P a,P b) { k.p.front()=a; k.p.back()=b; return k.nameless(); }
    // Why two surfaces have no common curve along their edge.
    [[noreturn]] void no_common_curve(const Side& s,const Curve& other) const {
        const auto f=s.face,g=side(s.partner).face;
        auto sine=[&](double t) { const P q=s.k(t); return norm(cross(normal(f,q),normal(g,q))); };
        double least=2,flattest=0,apart=0;
        P worst{};
        for (int i=0;i<=64;++i) {
            if (const double x=sine(i/64.);x<least) { least=x; flattest=i/64.; }
            if (const double x=std::max(off(f,g,s.k(i/64.)),off(f,g,other(i/64.)));x>apart) { apart=x; worst=s.k(i/64.); }
        }
        for (double h=1/128.;h>1e-9;h/=2) for (double t:{std::max(0.,flattest-h),std::min(1.,flattest+h)})
            if (const double x=sine(t);x<least) { least=x; flattest=t; }
        const std::string both=face(f)+" and "+face(g);
        if (least<1e-2) refuse("the surfaces of "+both+" become tangent on their edge (sine "+number(least)+"); the edges given lie "+number(s.gap)+
                               " apart and up to "+number(apart)+" off them, so no one curve through that point is their intersection",s.k(flattest));
        refuse("the surfaces of "+both+" do not meet all along their edge: the edges given lie up to "+number(apart)+" off them",worst);
    }
    Curve shared_edge(const Side& s,P a,P b) {
        const Side& o=side(s.partner);
        const Curve other=s.along?o.k:nurbs::times(o.k);
        const auto f=s.face,g=o.face;
        if (f==g) return between(s.k,a,b); // the seam of a closed surface
        // The copy to start from: of a closed edge the one whose vertex stays.
        Side from=s;
        if (closed(s) && leading(int(&s-sides_.data()))==s.partner) from.k=other;
        // A curve given that ends in the vertices and lies on both surfaces is their intersection.
        const bool touching=tangent(s);
        double best=1e300;
        const Curve* pick=nullptr; // the copy nearest to both surfaces, within the bound
        if (!touching || s.gap<=bound_) {
            for (const Curve* k:{&s.k,&other}) {
                if (norm(k->p.front()-a)>bound_ || norm(k->p.back()-b)>bound_) continue;
                const double w=off(f,g,points_of(*k));
                if (w<=bound_ && w<best) { best=w; pick=k; }
            }
            if (pick && best<=close_) { measure(*pick,s.k,other,f,g); return between(*pick,a,b); }
        }
        std::vector<Condition> also;
        if (touching) also.push_back(contact(from,g,a-from.begin(),b-from.end()));
        double error=0;
        // The planes across the edge follow the curve given, whose knots are where it crosses the knots of its surfaces; where that
        // does not give a smooth curve (its speed may vanish) they turn about an axis or stand across the chord.
        auto run=[&](const std::optional<rolling_ball::Fan>& fan) {
            auto at=[&](double u) {
                auto [x,t]=from.k.touch(u);
                if (fan) x=fan->start(u);
                x=x+(a-from.begin())*(1-u)+(b-from.end())*u;
                if (!meet({carrier(f),carrier(g),fan?fan->plane(u,1):plane_through(x,t)},x,size_,also))
                    refuse("the surfaces of "+face(f)+" and "+face(g)+" do not meet all along their edge",s.k(u));
                return x;
            };
            return rolling_ball::curve_through(at,fan?nullptr:&from.k,a,b,[&](P q) { return off(f,g,q); },size_,error);
        };
        const Curve k=in_plane(f,in_plane(g,[&] {
            const auto fan=rolling_ball::fan_of(from.k,closed(s),{from.begin(),a},{from.end(),b},{carrier(f),carrier(g)},size_);
            if (!fan) try { return run(fan); } catch (const Unsupported&) { no_common_curve(s,other); }
            try { return run(fan); } catch (const Unsupported&) {}
            try { return run(std::nullopt); } catch (const Unsupported&) {
                // Where the fit does not reach its bound the copy still coincides with the intersection.
                if (pick) return between(*pick,a,b);
                no_common_curve(s,other);
            }
        }()));
        if (const double w=off(f,g,points_of(k));!(w<=10*bound_))
            refuse("the shared edge of "+face(f)+" and "+face(g)+" stays "+number(w)+" off their surfaces",k(.5));
        deviation_=std::max(deviation_,error);
        measure(k,s.k,other,f,g);
        return k.nameless();
    }
    // A fitted curve on a plane lies in it exactly when its poles do.
    Curve in_plane(std::size_t f,Curve k) const {
        const Surface& d=carrier(f);
        if (d.kind==Surface::plane) for (std::size_t i=1;i+1<k.p.size();++i) k.p[i]=k.p[i]-d.z*dot(k.p[i]-d.o,d.z);
        return k;
    }
    // The distance between the shared edge and the two given, which the tolerance bounds.
    void measure(const Curve& k,const Curve& a,const Curve& b,std::size_t f,std::size_t g) {
        double w=0;
        for (const Curve* o:{&a,&b}) w=std::max({w,away(points_of(k),*o),away(points_of(*o),k)});
        if (!(w<=std::max(tol_,bound_)*(1+1e-9)+bound_))
            refuse("the surfaces of "+face(f)+" and "+face(g)+" meet "+number(w)+" from the edges given, more than the tolerance",k(.5));
        // Turned round it would bound the other side of its faces: of a ball the rest instead of the cap.
        if (!same_way(a,k)) refuse("the shared edge of "+face(f)+" and "+face(g)+" would run against the edges given",k(.5));
        out_.moved=std::max(out_.moved,w);
    }
    // A free edge keeps its curve; where an end moved the curve goes along, on its own surface.
    Curve free_edge(const Side& s,P a,P b) {
        const P da=a-s.begin(),db=b-s.end();
        const Surface& d=carrier(s.face);
        if (norm(da)<=bound_ && norm(db)<=bound_ && off(s.face,s.face,points_of(s.k))<=close_) return between(s.k,a,b);
        auto at=[&](double u) { return foot(d,s.k(u)+da*(1-u)+db*u); };
        double error=0;
        const Curve k=rolling_ball::curve_through(at,&s.k,a,b,[&](P q) { P n; return std::abs(distance(d,q,n)); },size_,error);
        deviation_=std::max(deviation_,error);
        return in_plane(s.face,k.nameless());
    }

    // ---- 5. shells
    // Neighbours run through their edge in opposite senses; spread from the first face of each shell.
    void shells() {
        std::vector<int> turn(faces_.size(),-1);
        std::vector<std::vector<int>> of(faces_.size());
        for (std::size_t i=0;i<sides_.size();++i) of[sides_[i].face].push_back(int(i));
        for (std::size_t first=0;first<faces_.size();++first) if (!gone_[first] && turn[first]<0) {
            turn[first]=0;
            std::vector<std::size_t> open{first};
            while (!open.empty()) {
                const auto f=open.back();
                open.pop_back();
                for (int i:of[f]) {
                    const auto& s=side(i);
                    if (s.partner<0) continue;
                    const auto g=side(s.partner).face;
                    const int want=s.along?1-turn[f]:turn[f];
                    if (turn[g]<0) { turn[g]=want; open.push_back(g); }
                    else if (turn[g]!=want) refuse("the faces have no common outside: "+faces(i,s.partner)+" contradict the others",s.k(.5));
                }
            }
        }
        Hull all;
        std::vector<int> now(point_.size(),-1),given;
        for (std::size_t c=0;c<point_.size();++c) if (corner_.root(int(c))==int(c)) { now[c]=int(all.points.size()); all.points.push_back(point_[c]); }
        for (auto& e:edges_) all.edges.push_back({now[std::size_t(e.a)],now[std::size_t(e.b)],e.k});
        all.deviation=deviation_;
        for (std::size_t f=0;f<faces_.size();++f) if (!gone_[f]) {
            rolling_ball::Face w{carrier(f),faces_[f].sense,std::vector<std::vector<int>>(faces_[f].loops.size())};
            std::vector<P> reach;
            for (int i:of[f]) {
                w.loops[side(i).loop].push_back(edge_[std::size_t(i)]);
                const auto q=points_of(edges_[std::size_t(std::abs(edge_[std::size_t(i)])-1)].k);
                reach.insert(reach.end(),q.begin(),q.end());
            }
            w.d=w.d.reaching(reach);
            if (turn[f]) rolling_ball::turn(w);
            add(all,std::move(w));
            given.resize(all.faces.size(),input_[f]);
        }
        std::vector<std::vector<int>> in;
        for (Hull& h:rolling_ball::parts(all,&in)) {
            Shell s;
            for (int f:in[out_.shells.size()]) s.face.push_back(given[std::size_t(f)]);
            std::vector<int> uses(h.edges.size(),0);
            for (auto& w:h.faces) for (auto& l:w.loops) for (int id:l) ++uses[std::size_t(std::abs(id)-1)];
            for (std::size_t e=0;e<uses.size();++e) if (uses[e]==1) s.free.push_back(int(e)+1);
            h.close_points=true; // the edges are known: no vertex of another edge divides them
            s.hull=std::move(h);
            out_.shells.push_back(std::move(s));
        }
    }
    // Is a pole of the sphere a corner of the face, between two of its meridians? Then its own axis serves best.
    static bool sector(const Hull& r,const rolling_ball::Face& w) {
        const auto& d=w.d;
        auto pole=[&](P q) { return norm(cross(q-d.o,d.z))<=1e-9*d.r; };
        bool any=false;
        for (auto& l:w.loops) for (int id:l) {
            const Curve& k=r.edges[std::size_t(std::abs(id)-1)].k;
            for (int i=1;i<16;++i) if (pole(k(i/16.))) return false;
            if (!pole(k(0)) && !pole(k(1))) continue;
            any=true;
            if (!(std::abs(dot(cross(k(.25)-d.o,k(.75)-d.o),d.z))<=1e-9*d.r*d.r)) return false;
        }
        return any;
    }
    // Without its seam, and a sphere with its poles away from its boundary. A whole sphere or torus has nothing but seams.
    static void add(Hull& r,rolling_ball::Face w) {
        int seams=0;
        auto loops=rolling_ball::without_seams(w.loops,seams);
        const bool whole=std::all_of(w.loops.begin(),w.loops.end(),[](const std::vector<int>& l) {
            return std::all_of(l.begin(),l.end(),[&](int id) { return std::find(l.begin(),l.end(),-id)!=l.end(); });
        });
        if (!whole) {
            w.loops=std::move(loops);
            if (w.d.kind==Surface::sphere && (!sector(r,w) || goes_all_round(rolling_ball::piece(r,w)))) {
                std::vector<P> axis; // of its circles: such an edge is then a parallel
                for (auto& l:w.loops) for (int id:l) {
                    const Curve& k=r.edges[std::size_t(std::abs(id)-1)].k;
                    if (rolling_ball::is_circular_arc(k)) axis.push_back(plane_through(k(0),cross(k(.25)-k(0),k(.6)-k(0))).z);
                }
                rolling_ball::choose_sphere_axis(w,r,axis);
            }
        }
        rolling_ball::add_face(r,std::move(w));
    }

    double tol_,size_=1;
    double bound_=0; // what lies within it coincides
    double close_=0; // a curve or point given is kept when it lies this close to its surfaces, otherwise it is computed again
   
    std::vector<int> input_;     // per face its number in what was given
    std::vector<Piece> faces_;
    std::vector<char> gone_;
    std::vector<Side> sides_;
    std::vector<Curve> wholes_;  // the edges that were cut
    Sets corner_;
    std::vector<std::vector<int>> at_corner_; // per set of corners the sides that end there
    std::vector<Pair> pairs_;
    std::vector<std::vector<std::size_t>> with_; // per side the pairs it is in
    std::vector<P> point_;
    std::vector<int> held_;      // per side, of a closed edge: what else ends in its vertex: nothing (0), a seam (1), another edge (2)
    std::vector<int> edge_;      // per side its edge, signed
    std::vector<rolling_ball::HullEdge> edges_;
    double deviation_=0;         // of fitted edges
    Sewn out_;
};
}

Sewn sew(const std::vector<Piece>& faces,double tolerance) {
    require(!faces.empty(),"sewing: no faces");
    require(std::isfinite(tolerance) && tolerance>=0,"sewing: a tolerance of zero or more expected");
    return Sewing(faces,tolerance).result();
}
}
