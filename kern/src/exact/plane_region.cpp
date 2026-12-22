// Booleans of plane regions bounded by polynomial curves.
//
// - Two curves meet where the resultant R(t) of x_a(t) - x_b(s) and y_a(t) - y_b(s) in s vanishes (Sederberg, Anderson and
//   Goldman 1984, Implicit representation of parametric curves and surfaces, CVGIP 28). Its real roots are isolated exactly.
// - A curve rises or falls in x or in y (otherwise it has to be cut first), so another curve that does the same is a graph
//   over it. Between two roots of R the sign of the difference D of the graphs does not change. It is evaluated exactly
//   at rational parameters on either side of a root: the curves cross there iff the signs differ. That holds for
//   every order of contact: smooth branches with contact of order k cross iff k is odd (Fulton 2008, Algebraic Curves,
//   section 3.3). No tolerance, and no derivative of the difference is needed.
// - Every curve is cut at the vertices on it and at the crossings; each piece has one side in and one side out, or drops
//   out (Requicha and Voelcker 1985, Boolean operations in solid modeling: boundary evaluation and merging algorithms).
//   Membership of a rational point of the piece: the parity of the crossings of a ray, exact.
#include "exact/plane_region.h"
#include "core/types.h"
#include "veelterm.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace wkern::exact {
namespace {
using algebra::BigInt;
using algebra::Poly;
using algebra::Real;

Q value(const std::vector<Q>& c,const Q& t) {
    Q r;
    for (std::size_t i=c.size();i-->0;) r=r*t+c[i];
    return r;
}
std::vector<Q> trimmed(std::vector<Q> c) {
    while (!c.empty() && !c.back().sign()) c.pop_back();
    return c;
}
std::vector<Q> derivative(const std::vector<Q>& c) {
    std::vector<Q> d;
    for (std::size_t i=1;i<c.size();++i) d.push_back(c[i]*Q(std::int64_t(i)));
    return trimmed(d);
}
// The polynomial c(t) - v times a positive integer.
Poly whole(const std::vector<Q>& c,const Q& v=Q()) {
    BigInt n=v.n;
    for (auto& q:c) n=n*(q.n/gcd(n,q.n));
    std::vector<BigInt> z;
    for (std::size_t i=0;i<c.size() || !i;++i) {
        const Q q=i<c.size()?(i?c[i]:c[i]-v):-v;
        z.push_back(q.t*(n/q.n));
    }
    return Poly(std::move(z));
}
bool inside_unit(const Real& r) { return compare(r,Real(0))>=0 && compare(r,Real(1))<=0; }
std::vector<Real> roots(const Poly& p) {
    std::vector<Real> out;
    if (p.degree()>0) for (auto& r:isolate(p)) if (inside_unit(r)) out.push_back(r);
    return out;
}
// A rational number strictly between a < b; k chooses among many.
Q between(const Real& a,const Real& b,int k=0) {
    while (compare(a.high(),b.low())>=0) { a.refine(); b.refine(); }
    static const int part[][2]={{1,2},{1,3},{2,5},{3,7},{5,11},{7,13},{8,17},{9,19}};
    return a.high()+(b.low()-a.high())*Q(BigInt(part[k][0]),BigInt(part[k][1]));
}
// The sign of the polynomial over (0, 1): 1 or -1 if it does not change (zeros without a change allowed), otherwise 0.
int sign_over_unit(const std::vector<Q>& c) {
    const Poly p=whole(c);
    if (p.degree()<0) return 0;
    std::vector<Real> at{Real(0)};
    for (auto& r:roots(p)) if (compare(r,Real(0))>0 && compare(r,Real(1))<0) at.push_back(r);
    at.push_back(Real(1));
    int s=0;
    for (std::size_t i=0;i+1<at.size();++i) {
        const int z=sign(p,between(at[i],at[i+1]));
        if (s && z!=s) return 0;
        s=z;
    }
    return s;
}
}

Point2 PlaneCurve::at(const Q& t) const { return {value(c[0],t),value(c[1],t)}; }
PlaneCurve PlaneCurve::part(const Q& from,const Q& to) const {
    PlaneCurve out;
    const Q d=to-from;
    for (int k=0;k<2;++k) { // Horner with the polynomial from + d s
        std::vector<Q> r;
        for (std::size_t i=c[k].size();i-->0;) {
            std::vector<Q> n(r.size()+1);
            for (std::size_t j=0;j<r.size();++j) { n[j]=n[j]+r[j]*from; n[j+1]=n[j+1]+r[j]*d; }
            n[0]=n[0]+c[k][i];
            r=std::move(n);
        }
        out.c[k]=trimmed(r);
    }
    return out;
}
std::vector<Point2> PlaneCurve::poles() const {
    const std::size_t n=std::max<std::size_t>({c[0].size(),c[1].size(),2})-1;
    std::vector<Point2> out(n+1);
    // b_j = sum over i <= j of C(j, i) / C(n, i) a_i
    for (int k=0;k<2;++k) for (std::size_t j=0;j<=n;++j) {
        Q f(1);
        for (std::size_t i=0;i<=j && i<c[k].size();++i) {
            out[j][k]=out[j][k]+c[k][i]*f;
            f=f*Q(std::int64_t(j-i),std::int64_t(n>i?n-i:1));
        }
    }
    return out;
}
PlaneCurve bezier(const std::vector<Point2>& b) {
    PlaneCurve out;
    const std::size_t n=b.size()-1;
    // a_i = C(n, i) times the i-th forward difference of the poles
    for (int k=0;k<2;++k) {
        std::vector<Q> d;
        for (auto& p:b) d.push_back(p[k]);
        Q f(1);
        for (std::size_t i=0;i<=n;++i) {
            out.c[k].push_back(d[0]*f);
            for (std::size_t j=0;j+1<d.size();++j) d[j]=d[j+1]-d[j];
            d.pop_back();
            f=f*Q(std::int64_t(n-i),std::int64_t(i+1));
        }
        out.c[k]=trimmed(out.c[k]);
    }
    return out;
}
PlaneCurve segment(const Point2& a,const Point2& b) { return bezier({a,b}); }

int trend(const std::vector<Q>& c) { return sign_over_unit(derivative(c)); }
bool positive(const std::vector<Q>& c) { return roots(whole(c)).empty() && value(c,Q()).sign()>0; }
bool positive_between(const std::vector<Q>& c) {
    for (auto& r:roots(whole(c))) if (compare(r,Real(0)) && compare(r,Real(1))) return false;
    return value(c,Q(1,2)).sign()>0;
}
bool farther(const PlaneCurve& a,const Point2& m,const Q& r) {
    std::vector<Q> d{-r*r};
    for (int k=0;k<2;++k) {
        auto c=a.c[k];
        if (c.empty()) c.push_back(Q());
        c[0]=c[0]-m[k];
        if (d.size()<2*c.size()-1) d.resize(2*c.size()-1);
        for (std::size_t i=0;i<c.size();++i) for (std::size_t j=0;j<c.size();++j) d[i+j]=d[i+j]+c[i]*c[j];
    }
    return positive(d);
}

namespace {
// The parameter in [0, 1] where the coordinate k, which rises or falls, has the value v.
std::optional<Real> parameter(const PlaneCurve& a,int k,const Q& v) {
    for (auto& r:roots(whole(a.c[k],v))) return r;
    return {};
}
struct Arc {
    PlaneCurve c;
    int body;
    int trend_of[2];
    int a,b;                                // vertices at its ends
    std::vector<std::pair<Real,int>> cuts;  // parameter and vertex, the ends excluded
    bool straight() const { return c.c[0].size()<=2 && c.c[1].size()<=2; }
    int along() const { return trend_of[0]?0:1; } // a coordinate that rises or falls
};

struct Arrangement {
    std::vector<Region2> regions;
    std::vector<Arc> arcs;
    std::vector<std::array<double,2>> places;
    std::vector<int> same; // union-find over the vertices
    double size=0;

    int find(int v) const { while (same[v]!=v) v=same[v]; return v; }
    int vertex(std::array<double,2> p) { places.push_back(p); same.push_back(int(same.size())); return int(same.size())-1; }

    std::optional<Real> on(const Arc& a,const Point2& p) const {
        const int k=a.along();
        auto t=parameter(a.c,k,p[k]);
        if (t && sign(whole(a.c.c[1-k],p[1-k]),*t)) return {};
        return t;
    }
    // A cut at t; where one was already, it is the same vertex.
    void cut(Arc& a,const Real& t,int v) {
        if (!compare(t,Real(0))) { same[find(v)]=find(a.a); return; }
        if (!compare(t,Real(1))) { same[find(v)]=find(a.b); return; }
        for (auto& [s,w]:a.cuts) if (!compare(s,t)) { same[find(v)]=find(w); return; }
        a.cuts.push_back({t,v});
    }
    bool known(const Arc& a,const Real& t,const Arc& b) const {
        auto of=[&](const Arc& x,int v) {
            if (find(x.a)==v || find(x.b)==v) return true;
            for (auto& c:x.cuts) if (find(c.second)==v) return true;
            return false;
        };
        if (!compare(t,Real(0))) return of(b,find(a.a));
        if (!compare(t,Real(1))) return of(b,find(a.b));
        for (auto& [s,v]:a.cuts) if (!compare(s,t)) return of(b,find(v));
        return false;
    }
    // The coordinate k of b minus that of a at t, where the other coordinates agree; no value outside the range of b.
    std::optional<int> above(const Arc& a,const Q& t,const Arc& b,int k) const {
        const Point2 p=a.c.at(t);
        const auto s=parameter(b.c,1-k,p[1-k]);
        if (!s) return {};
        return sign(whole(b.c.c[k],p[k]),*s);
    }
    void meet(Arc& a,Arc& b);
    void crossing(Arc& a,const Real& t,Arc& b);
};

double approximate(const std::vector<Q>& c,const Real& t) {
    t.refine(100);
    return value(c,(t.low()+t.high())*Q(1,2)).value();
}

void Arrangement::crossing(Arc& a,const Real& t,Arc& b) {
    require(a.body!=b.body,"region: its boundary crosses itself");
    const int v=vertex({approximate(a.c.c[0],t),approximate(a.c.c[1],t)});
    cut(a,t,v);
    // The parameter on b is a root of the other resultant; the nearest one, isolated from the others.
    const int k=b.along();
    std::vector<Poly> x,y; // coefficients of powers of t in Z[s]
    auto pair=[&](int j,std::vector<Poly>& out) {
        BigInt na(1),nb(1);
        const Poly pa=whole(a.c.c[j]),pb=whole(b.c.c[j]);
        for (auto& q:a.c.c[j]) na=na*(q.n/gcd(na,q.n));
        for (auto& q:b.c.c[j]) nb=nb*(q.n/gcd(nb,q.n));
        for (int i=0;i<=std::max(pa.degree(),0);++i) out.push_back(Poly(pa[i]*nb));
        out[0]=out[0]-pb*Poly(na);
    };
    pair(0,x); pair(1,y);
    auto s=roots(resultant(x,y));
    require(!s.empty(),"region: crossing without a parameter on the second curve");
    // b passes that value of its coordinate k once, so only one root comes near it.
    const double at=approximate(a.c.c[k],t);
    const Real* found=nullptr;
    for (auto& r:s) if (std::abs(approximate(b.c.c[k],r)-at)<=1e-13*size) {
        require(!found,"region: two crossings below the resolution");
        found=&r;
    }
    require(found,"region: crossing without a parameter on the second curve");
    cut(b,*found,v);
}

void Arrangement::meet(Arc& a,Arc& b) {
    // A box around the poles first.
    for (int k=0;k<2;++k) {
        auto range=[&](const Arc& x) {
            const auto p=x.c.poles();
            auto r=std::minmax_element(p.begin(),p.end(),[&](const Point2& u,const Point2& v) { return compare(u[k],v[k])<0; });
            return std::pair<Q,Q>{(*r.first)[k],(*r.second)[k]};
        };
        const auto u=range(a),v=range(b);
        if (compare(u.second,v.first)<0 || compare(v.second,u.first)<0) return;
    }
    int k=-1; // both are graphs over coordinate k
    for (int j=0;j<2 && k<0;++j) if (a.trend_of[j] && b.trend_of[j]) k=j;
    if (k<0) {
        // A curve that only runs along one axis against a line square to that axis.
        Arc& l=a.straight()?a:b;
        Arc& c=a.straight()?b:a;
        require(l.straight(),"region: cut curves that turn back in x and in y at those points first");
        const int j=c.along();
        const auto t=parameter(c.c,j,l.c.c[j].empty()?Q():l.c.c[j][0]);
        if (!t || known(c,*t,l)) return;
        const Point2 p=l.c.at(Q()),q=l.c.at(Q(1));
        const int u=sign(whole(c.c.c[1-j],p[1-j]),*t),v=sign(whole(c.c.c[1-j],q[1-j]),*t);
        if (u*v<0) crossing(c,*t,l);
        return;
    }
    std::vector<Poly> x,y; // coefficients of powers of s in Z[t]
    auto pair=[&](int j,std::vector<Poly>& out) {
        BigInt na(1),nb(1);
        const Poly pa=whole(a.c.c[j]),pb=whole(b.c.c[j]);
        for (auto& q:a.c.c[j]) na=na*(q.n/gcd(na,q.n));
        for (auto& q:b.c.c[j]) nb=nb*(q.n/gcd(nb,q.n));
        for (int i=0;i<=std::max(pb.degree(),0);++i) out.push_back(Poly(pb[i]*na));
        out[0]=out[0]-pa*Poly(nb);
    };
    pair(0,x); pair(1,y);
    const Poly R=resultant(x,y);
    if (R.degree()<0) {
        // On one algebraic curve. Then they lie on each other between their vertices, or (two lines) are apart.
        bool same_curve=a.straight() && b.straight();
        if (!same_curve) for (auto& c:{b.c,b.c.part(Q(1),Q(0))}) {
            bool all=true;
            for (int j=0;j<2;++j) {
                all=all && c.c[j].size()==a.c.c[j].size();
                for (std::size_t i=0;all && i<c.c[j].size();++i) all=!compare(c.c[j][i],a.c.c[j][i]);
            }
            same_curve=same_curve || all;
        }
        require(same_curve,"region: two curves share a piece of one curve");
        return;
    }
    const auto r=roots(R);
    for (std::size_t i=0;i<r.size();++i) {
        const Real& t=r[i];
        if (known(a,t,b) || !compare(t,Real(0)) || !compare(t,Real(1))) continue; // an end on b is a vertex, seen before
        // Rational parameters on both sides, with no other root between, where b is still there.
        const Real before=i?r[i-1]:Real(0),after=i+1<r.size()?r[i+1]:Real(1);
        const Poly graph=whole(b.c.c[k]);
        std::optional<int> below,over;
        Q lo=between(before,t),hi=between(t,after);
        // Is b there at t itself, away from its ends? (At an end of b, a passes a vertex or misses b.)
        const int u=sign(whole(a.c.c[k],b.c.at(Q())[k]),t),v=sign(whole(a.c.c[k],b.c.at(Q(1))[k]),t);
        if (u*v>=0) continue;
        for (;;) {
            if (!below) below=above(a,lo,b,1-k);
            if (!over) over=above(a,hi,b,1-k);
            if (below && over) break;
            if (!below) lo=between(Real(lo),t);
            if (!over) hi=between(t,Real(hi));
        }
        if (*below!=*over) { crossing(a,t,b); continue; }
        // No crossing: a complex or outer solution, or a contact.
        t.refine(100);
        const Q m=(t.low()+t.high())*Q(1,2);
        const Point2 p=a.c.at(m);
        const auto s=parameter(b.c,k,p[k]);
        require(!s || std::abs(approximate(b.c.c[1-k],*s)-p[1-k].value())>1e-9*size,
            a.body==b.body?"region: its boundary touches itself":"region: two boundaries touch without crossing");
    }
}

}
int orientation(const Loop2& l) { // the sign of the integral of x dy - y dx
    Q sum;
    for (auto& c:l) {
        const auto dx=derivative(c.c[0]),dy=derivative(c.c[1]);
        auto add=[&](const std::vector<Q>& f,const std::vector<Q>& g,int s) {
            for (std::size_t i=0;i<f.size();++i) for (std::size_t j=0;j<g.size();++j)
                sum=sum+f[i]*g[j]*Q(std::int64_t(s),std::int64_t(i+j+1));
        };
        add(c.c[0],dy,1); add(c.c[1],dx,-1);
    }
    return sum.sign();
}
namespace {
bool contains(const Loop2& l,const Point2& p,bool& clear) {
    // A ray in direction x if no vertex lies on its line, otherwise in direction y.
    int k=-1;
    for (int j:{1,0}) if (k<0) {
        bool free=true;
        for (auto& c:l) free=free && compare(c.at(Q())[j],p[j]);
        if (free) k=j;
    }
    clear=k>=0;
    if (!clear) return false;
    bool in=false;
    for (auto& c:l) {
        const Poly f=whole(c.c[k],p[k]),g=whole(c.c[1-k],p[1-k]);
        if (f.degree()<1) continue;
        std::vector<Real> at{Real(0)};
        for (auto& r:roots(f)) at.push_back(r);
        at.push_back(Real(1));
        for (std::size_t i=1;i+1<at.size();++i)
            if (sign(f,between(at[i-1],at[i]))*sign(f,between(at[i],at[i+1]))<0 && sign(g,at[i])>0) in=!in;
    }
    return in;
}
}

bool contains(const Region2& r,const Point2& p) {
    bool in=false;
    for (auto& l:r) {
        bool clear;
        const bool inside=contains(l,p,clear);
        require(clear,"region: no clear ray from the point");
        in=in!=inside;
    }
    return in;
}

std::vector<std::vector<Side>> boundary(std::vector<Region2> regions,const std::vector<char>& operations) {
    require(!regions.empty() && operations.size()+1==regions.size(),"region: one operation per further region expected");
    Arrangement m;
    std::vector<std::pair<Point2,int>> corners;
    auto corner=[&](const Point2& p) {
        for (auto& [q,v]:corners) if (!compare(p[0],q[0]) && !compare(p[1],q[1])) return v;
        corners.push_back({p,m.vertex({p[0].value(),p[1].value()})});
        return corners.back().second;
    };
    for (std::size_t b=0;b<regions.size();++b) {
        auto& r=regions[b];
        require(!r.empty(),"region without a boundary");
        for (std::size_t i=0;i<r.size();++i) {
            auto& l=r[i];
            const int s=orientation(l);
            require(s!=0,"region: a boundary without area");
            if ((s>0)!=(i==0)) { // the outer one counterclockwise, a hole clockwise: what is in lies on the left
                std::reverse(l.begin(),l.end());
                for (auto& c:l) c=c.part(Q(1),Q(0));
            }
            for (std::size_t j=0;j<l.size();++j) {
                Arc a{l[j],int(b),{trend(l[j].c[0]),trend(l[j].c[1])},corner(l[j].at(Q())),corner(l[j].at(Q(1))),{}};
                require(a.a!=a.b && a.b==corner(l[(j+1)%l.size()].at(Q())),"region: its boundary is not closed");
                require(a.trend_of[0] || a.trend_of[1],"region: a curve that turns back in x and in y has to be cut there first");
                m.arcs.push_back(std::move(a));
            }
        }
    }
    for (auto& p:m.places) m.size=std::max({m.size,std::abs(p[0]),std::abs(p[1])});
    // Vertices on other curves.
    for (auto& a:m.arcs) for (auto& [p,v]:corners) {
        if (v==a.a || v==a.b) continue;
        const auto t=m.on(a,p);
        if (!t) continue;
        for (auto& b:m.arcs) require(b.body!=a.body || (b.a!=v && b.b!=v),"region: its boundary touches itself");
        m.cut(a,*t,v);
    }
    for (std::size_t i=0;i<m.arcs.size();++i) for (std::size_t j=i+1;j<m.arcs.size();++j) m.meet(m.arcs[i],m.arcs[j]);
    for (auto& r:regions) for (std::size_t i=1;i<r.size();++i) for (std::size_t j=0;j<r.size();++j) if (i!=j) {
        // A point of the hole: in the outer boundary, not in another hole.
        bool clear=false,in=false;
        for (int k=1;k<8 && !clear;++k) in=contains(r[j],r[i][0].at(Q(k,9)),clear);
        require(clear && in==(j==0),"region: a hole outside its boundary or in another hole");
    }

    struct Piece { int arc; Real from,to; int a,b; bool forward; };
    std::vector<Piece> kept;
    for (int i=0;i<int(m.arcs.size());++i) {
        auto& a=m.arcs[i];
        auto cuts=a.cuts;
        std::stable_sort(cuts.begin(),cuts.end(),[](auto& x,auto& y) { return compare(x.first,y.first)<0; });
        cuts.insert(cuts.begin(),{Real(0),a.a});
        cuts.push_back({Real(1),a.b});
        for (std::size_t j=0;j+1<cuts.size();++j) {
            const Real &t0=cuts[j].first,&t1=cuts[j+1].first;
            bool left=false,right=false,drop=false;
            for (std::size_t b=0;b<regions.size();++b) {
                bool l=true,r=false; // of region b, on both sides of the piece
                if (int(b)!=a.body) {
                    const Arc* on=nullptr;
                    const Point2 p=a.c.at(between(t0,t1));
                    for (auto& c:m.arcs) if (c.body==int(b) && m.on(c,p)) on=&c;
                    if (on) {
                        const int k=a.trend_of[0] && on->trend_of[0]?0:1;
                        l=a.trend_of[k]==on->trend_of[k]; r=!l;
                        drop=drop || int(b)<a.body; // the piece of the earlier region stands for both
                    } else {
                        bool clear=false;
                        for (int n=0;n<8 && !clear;++n) {
                            l=false; clear=true;
                            for (auto& loop:regions[b]) { bool c; const bool in=contains(loop,a.c.at(between(t0,t1,n)),c); clear=clear && c; l=l!=in; }
                        }
                        require(clear,"region: no clear ray from a piece of the boundary");
                        r=l;
                    }
                }
                auto fold=[&](bool& in,bool x) {
                    if (!b) in=x;
                    else in=operations[b-1]=='+'?in||x:operations[b-1]=='-'?in&&!x:in&&x;
                };
                fold(left,l); fold(right,r);
            }
            if (drop || left==right) continue;
            Piece p{i,t0,t1,m.find(cuts[j].second),m.find(cuts[j+1].second),left};
            if (!left) std::swap(p.a,p.b);
            kept.push_back(p);
        }
    }
    require(!kept.empty(),"region: nothing is left");
    std::map<int,int> next;
    for (int i=0;i<int(kept.size());++i)
        require(next.emplace(kept[i].a,i).second,"region: the result touches itself in a point");
    std::vector<std::vector<Side>> out;
    std::vector<char> done(kept.size());
    for (std::size_t s=0;s<kept.size();++s) if (!done[s]) {
        std::vector<Piece> l;
        for (int i=int(s);!done[i];) {
            done[i]=1;
            l.push_back(kept[i]);
            const auto n=next.find(kept[i].b);
            require(n!=next.end(),"region: open boundary");
            i=n->second;
        }
        // A cut where nothing changes goes: two pieces of one curve, or two lines in line.
        auto joins=[&](const Piece& p,const Piece& q) {
            const Arc &a=m.arcs[p.arc],&b=m.arcs[q.arc];
            if (p.arc==q.arc) return true;
            if (!a.straight() || !b.straight()) return false;
            auto d=[](const Arc& x,int k) { return x.c.c[k].size()>1?x.c.c[k][1]:Q(); };
            return !compare(d(a,0)*d(b,1),d(a,1)*d(b,0));
        };
        for (std::size_t i=0;i<l.size() && l.size()>2;) {
            Piece& p=l[i];
            Piece& q=l[(i+1)%l.size()];
            if (!joins(p,q)) { ++i; continue; }
            if (p.arc==q.arc) { if (p.forward) p.to=q.to; else p.from=q.from; }
            p.b=q.b; // two lines: from here on the segment between its vertices
            l.erase(l.begin()+std::ptrdiff_t((i+1)%l.size()));
            if (i>=l.size()) break;
        }
        auto& sides=out.emplace_back();
        for (auto& p:l) {
            const Arc& a=m.arcs[p.arc];
            Side side;
            if (a.straight()) side.resize(2);
            else {
                auto rational=[](const Real& t) { t.refine(100); return (t.low()+t.high())*Q(1,2); };
                Q u=rational(p.from),v=rational(p.to);
                if (!p.forward) std::swap(u,v);
                for (auto& q:a.c.part(u,v).poles()) side.push_back({q[0].value(),q[1].value()});
            }
            side.front()=m.places[p.a]; side.back()=m.places[p.b];
            sides.push_back(std::move(side));
        }
    }
    return out;
}
}
