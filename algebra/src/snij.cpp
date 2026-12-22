// Intersection points of three surfaces with a Gröbner basis (Buchberger) and the quotient algebra; turning
// points and sections.
#include "snij.h"
#include "ruimte.h"
#include <algorithm>
#include <map>
#include <set>
#include <tuple>

namespace algebra {
namespace {
using namespace detail;

// Graded reverse lex, largest monomial first.
struct Mon {
    int x[3]{};
    int degree() const { return x[0]+x[1]+x[2]; }
    bool operator<(const Mon& b) const {
        if (degree()!=b.degree()) return degree()>b.degree();
        for (int i=2;i>=0;--i) if (x[i]!=b.x[i]) return x[i]<b.x[i];
        return false;
    }
    bool divides(const Mon& b) const {
        for (int i=0;i<3;++i) if (x[i]>b.x[i]) return false;
        return true;
    }
};
Mon operator+(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]+=b.x[i];
    return a;
}
Mon operator-(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]-=b.x[i];
    return a;
}
Mon unite(Mon a,const Mon& b) {
    for (int i=0;i<3;++i) a.x[i]=(std::max)(a.x[i],b.x[i]);
    return a;
}
Mon unit(int i) { Mon m; m.x[i]=1; return m; }

struct Many {
    std::map<Mon,BigInt> c;
    Many()=default;
    Many(Coord n):Many(BigInt(n)) {}
    Many(const BigInt& n) { if (n.sign()) c.emplace(Mon{},n); }
    Many(Mon m) { c.emplace(m,1); }
    Mon head() const { return c.begin()->first; }
    const BigInt& leader() const { return c.begin()->second; }
    void tally(Mon m,const BigInt& v) {
        if (!v.sign()) return;
        auto& a=c[m];
        a+=v;
        if (!a.sign()) c.erase(m);
    }
    void append(const Many& b,Mon m,const BigInt& f) {
        for (auto& [k,v]:b.c) tally(k+m,f*v);
    }
    void mul(const BigInt& f) {
        if (compare(f,1)) for (auto& a:c) a.second=a.second*f;
    }
    void short_len(BigInt* denominator=nullptr) {
        if (c.empty()) return;
        BigInt g=denominator ? *denominator : BigInt(0);
        for (auto& a:c) {
            g=gcd(g,a.second);
            if (g.bits()==1) break;
        }
        if (!denominator && leader().sign()<0) g=-g;
        if (compare(g,1)) {
            for (auto& a:c) a.second=a.second/g;
            if (denominator) *denominator=*denominator/g;
        }
    }
    Many off(int i) const {
        Many a;
        for (auto& [m,v]:c) if (m.x[i]) a.tally(m-unit(i),v*m.x[i]);
        return a;
    }
};
Many operator+(Many a,const Many& b) { a.append(b,{},1); return a; }
Many operator-(Many a,const Many& b) { a.append(b,{},-1); return a; }
Many operator*(const Many& a,const Many& b) {
    Many v;
    for (auto& [m,f]:a.c) v.append(b,m,f);
    return v;
}
Many function(const Surface& d) {
    return implicit<Many>(d,{unit(0),unit(1),unit(2)},1);
}

using Base=std::vector<Many>;
// Pseudo-division over Z, optionally keeping the exact scale.
void reduce(Many& a,const Base& base,BigInt* denominator=nullptr) {
    auto i=a.c.begin();
    while (i!=a.c.end()) {
        const auto m=i->first;
        const Many* divisor=nullptr;
        for (auto& b:base) if (b.head().divides(m)) {
            if (!divisor || b.c.size()<divisor->c.size()) divisor=&b;
        }
        if (!divisor) { ++i; continue; }
        const auto& b=*divisor;
        const auto g=gcd(b.leader(),i->second);
        const auto f=b.leader()/g, h=i->second/g;
        a.mul(f);
        if (denominator) *denominator=*denominator*f;
        a.append(b,m-b.head(),-h);
        if (!a.c.empty() && a.leader().bits()>2048) a.short_len(denominator);
        i=a.c.upper_bound(m);
    }
    a.short_len(denominator);
}

// Buchberger with the product and chain criteria. The queue takes pairs with a small degree of the least common
// multiple first.
Base groebner(Base input) {
    Base base;
    std::set<std::tuple<int,int,int>> pairs;
    std::set<std::pair<int,int>> processed;
    auto append=[&](Many a) {
        reduce(a,base);
        if (a.c.empty()) return;
        int n=int(base.size());
        for (int i=0;i<n;++i) {
            auto m=base[i].head(), b=a.head();
            int d=unite(m,b).degree();
            if (d==m.degree()+b.degree()) processed.emplace(i,n);
            else pairs.emplace(d,i,n);
        }
        base.push_back(std::move(a));
    };
    for (auto& p:input) append(std::move(p));
    while (!pairs.empty()) {
        if (!base.back().head().degree()) break;
        auto [degree,i,j]=*pairs.begin();
        pairs.erase(pairs.begin());
        const auto& a=base[i];
        const auto& b=base[j];
        Mon m=unite(a.head(),b.head());
        bool done=false;
        for (int h=0;h<int(base.size());++h) {
            if (h==i || h==j || !base[h].head().divides(m)) continue;
            if (processed.count(std::minmax(i,h)) && processed.count(std::minmax(j,h))) {
                done=true;
                break;
            }
        }
        processed.emplace(i,j);
        if (done) continue;
        auto g=gcd(a.leader(),b.leader());
        Many s;
        s.append(a,m-a.head(),b.leader()/g);
        s.append(b,m-b.head(),-(a.leader()/g));
        append(std::move(s));
    }
    return base;
}

// Standard monomials form a basis of the finite quotient space.
bool monomials(const Base& base,std::vector<Mon>& row) {
    bool bounded[3]{};
    for (auto& p:base) {
        auto m=p.head();
        if (!m.degree()) return true; // the ideal contains 1
        for (int i=0;i<3;++i) if (m.x[i]==m.degree()) bounded[i]=true;
    }
    if (!bounded[0] || !bounded[1] || !bounded[2]) return false;
    std::set<Mon> seen;
    row.push_back({});
    for (size_t j=0;j<row.size();++j) for (int i=0;i<3;++i) {
        auto m=row[j]+unit(i);
        if (!seen.insert(m).second) continue;
        if (std::none_of(base.begin(),base.end(),[m](auto& p){return p.head().divides(m);}))
            row.push_back(m);
    }
    return true;
}
Space matrices(const Base& base,const std::vector<Mon>& row) {
    const auto n=row.size();
    std::map<Mon,size_t> index;
    for (size_t j=0;j<n;++j) index[row[j]]=j;
    Space r{{},1};
    std::array<Row,3> divisors;
    for (int i=0;i<3;++i) {
        auto& m=r.m[i];
        m=Matrix(n,Row(n));
        for (size_t j=0;j<n;++j) {
            BigInt d=1;
            Many a(row[j]+unit(i));
            reduce(a,base,&d);
            for (auto& [k,c]:a.c) m[j][index.at(k)]=c;
            divisors[i].push_back(d);
            r.d=lcm(r.d,d);
        }
    }
    for (int i=0;i<3;++i) for (size_t j=0;j<n;++j) {
        auto f=r.d/divisors[i][j];
        for (auto& x:r.m[i][j]) if (x.sign()) x=x*f;
    }
    return r;
}

// Tr(ab) has exactly the nilradical as kernel (characteristic zero). At a non-simple tangent point the original
// algebra can need more than one generator. In the reduced quotient T suffices.
Matrix trace_shape(const Space& r,const std::vector<Mon>& row) {
    const size_t n=row.size();
    std::map<Mon,size_t> pos;
    std::vector<Matrix> mul(n,Matrix(n));
    Row trace(n);
    int degree=row.back().degree();
    Row scale_by(degree+1,1);
    for (int i=1;i<=degree;++i) scale_by[i]=scale_by[i-1]*r.d;
    for (size_t j=0;j<n;++j) {
        const auto& m=row[j];
        pos[m]=j;
        if (!j) {
            for (size_t k=0;k<n;++k) { mul[0][k].resize(n); mul[0][k][k]=1; }
        } else {
            int i=m.x[0]?0:m.x[1]?1:2;
            auto& prior=mul[pos.at(m-unit(i))];
            for (size_t k=0;k<n;++k) mul[j][k]=apply_map(r.m[i],prior[k]);
        }
        for (size_t k=0;k<n;++k) trace[j]+=mul[j][k][k];
        trace[j]=trace[j]*scale_by[degree-m.degree()];
    }
    Matrix h(n,Row(n));
    for (size_t j=0;j<n;++j) for (size_t i=0;i<n;++i)
        for (size_t k=0;k<n;++k) h[i][j]+=trace[k]*mul[j][i][k];
    return h; // each row its own nonzero scale
}

Slice solve(Base input,std::shared_ptr<const Definition> source) {
    auto base=groebner(std::move(input));
    std::vector<Mon> row;
    if (!monomials(base,row)) return {{},true};
    if (row.empty()) return {};
    auto r=matrices(base,row);
    Shape v;
    // A pair of distinct complex points excludes at most two values of k.
    if (!convert(r,0,v) && !convert(r,1,v)) {
        auto h=trace_shape(r,row);
        BigInt k=0;
        while (!convert(r,k,v,h)) k+=1;
    }
    Slice s;
    for (auto& t:isolate(v.f)) s.points.emplace_back(t,v.p,v.d,source);
    return s;
}
bool same(const Surface& a,const Surface& b) {
    return a.kind==b.kind && a.p==b.p && a.axis==b.axis && a.r==b.r && a.R==b.R
        && !compare(a.d,b.d) && !compare(a.tan2,b.tan2);
}
// Two independent planes give a straight line at once. Choose the free coordinate at the first nonzero 2x2
// minor.
bool straight_line(const Surface& a,const Surface& b,const Surface& c,
            const std::shared_ptr<const Definition>& source,Slice& out) {
    for (int h=0;h<3;++h) {
        int i=(h+1)%3, j=(h+2)%3;
        BigInt d=BigInt(a.axis[i])*b.axis[j]-BigInt(a.axis[j])*b.axis[i];
        if (!d.sign()) continue;
        auto t=Poly::x();
        auto e=Poly(a.d)-t*a.axis[h], f=Poly(b.d)-t*b.axis[h];
        std::array<Poly,3> xyz;
        xyz[h]=t*d;
        xyz[i]=e*b.axis[j]-f*a.axis[j];
        xyz[j]=f*a.axis[i]-e*b.axis[i];
        auto g=implicit(c,xyz,Poly(d));
        if (g.degree()<0) out.component=true;
        else for (auto& w:isolate(g)) out.points.emplace_back(w,xyz,d,source);
        return true;
    }
    return false;
}
}

Slice cut(const Surface& a,const Surface& b,const Surface& c) {
    std::shared_ptr<const Definition> source=std::make_shared<Definition>(Definition{{a,b,c},{}});
    Slice out;
    if (a.kind==Kind::plane && b.kind==Kind::plane && straight_line(a,b,c,source,out)) return out;
    if (b.kind==Kind::plane && c.kind==Kind::plane && straight_line(b,c,a,source,out)) return out;
    if (c.kind==Kind::plane && a.kind==Kind::plane && straight_line(c,a,b,source,out)) return out;
    return solve({function(a),function(b),function(c)},source);
}
Slice turning_points(const Surface& a,const Surface& b,Vector direction) {
    if (direction==Vector{}) throw std::invalid_argument("no projection direction");
    auto f=function(a),g=function(b);
    Many h;
    for (int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        h=h+Many(direction[i])*(f.off(j)*g.off(k)-f.off(k)*g.off(j));
    }
    auto source=std::make_shared<Definition>(Definition{{a,b},direction});
    return solve({f,g,h},source);
}

Section section(const Surface& a,const Surface& b,int axis,const Real& t) {
    if (axis<0 || axis>=3) throw std::out_of_range("projection axis");
    Many p;
    Poly f=t.exact_rational() ? Poly::x()*t.low().n-t.low().t : t.poly();
    for (int i=0;i<=f.degree();++i) {
        Mon m;
        m.x[axis]=i;
        p.tally(m,f[i]);
    }
    auto source=std::make_shared<Definition>(Definition{{a,b},{}});
    auto s=solve({function(a),function(b),p},source);
    if (s.component) return {{},true};
    std::vector<Point> points;
    for (auto& q:s.points)
        if (f.degree()==1 || !compare(coordinate(q,axis),t)) points.push_back(q);
    std::sort(points.begin(),points.end(),[axis](auto& u,auto& v){
        int c=along(u,v,(axis+1)%3);
        return (c ? c : along(u,v,(axis+2)%3))<0;
    });
    std::vector<CurvePoint> out;
    for (auto& q:points) out.push_back({a,b,axis,t,out.size(),q});
    return {std::move(out),false};
}
int compare(const CurvePoint& a,const CurvePoint& b) {
    if (a.axis!=b.axis || a.branch!=b.branch || !same(a.a,b.a) || !same(a.b,b.b))
        throw std::invalid_argument("no common branch");
    return order(a.t,b.t);
}
} // namespace algebra
