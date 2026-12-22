// Finite algebras: conversion to one primitive element via a separating linear projection.
#include "ruimte.h"
#include <algorithm>

namespace algebra::detail {
BigInt lcm(const BigInt& a, const BigInt& b) {
    return absolute(a*(b/gcd(a,b)));
}

Row apply_map(const Matrix& m, const Row& v) {
    Row sum(v.size());
    for (size_t j=0; j<v.size(); ++j) if (v[j].sign())
        for (size_t i=0; i<v.size(); ++i)
            if (m[j][i].sign()) sum[i] += m[j][i]*v[j];
    return sum;
}
namespace {
void simplify(Row& v) {
    BigInt d;
    for (const auto& a:v) if (a.sign()) {
        d=gcd(d,a);
        if (d.bits()==1) return;
    }
    if (d.sign()) for (auto& a:v) if (a.sign()) a=a/d;
}
struct Relations {
    // The first n places hold a vector, followed by its expression
    // in 1,T,...,T^n and one extra column for a coordinate.
    const size_t n;
    const Matrix& trace;
    Matrix base;
    std::vector<size_t> pivot;
    Row row(const Row& v) const {
        Row a=trace.empty() ? v : apply_map(trace,v);
        a.resize(2*n+2);
        return a;
    }
    bool dependent(Row& v) {
        for (size_t j=0;j<pivot.size();++j) {
            const auto& b=base[j];
            const size_t p=pivot[j];
            if (!v[p].sign()) continue;
            const auto d=gcd(v[p],b[p]), u=b[p]/d, w=v[p]/d;
            for (size_t i=0;i<v.size();++i)
                if (v[i].sign() || b[i].sign()) v[i]=v[i]*u-b[i]*w;
            simplify(v);
        }
        for (size_t i=0;i<n;++i) if (v[i].sign()) {
            simplify(v);
            base.push_back(std::move(v));
            pivot.push_back(i);
            return false;
        }
        return true;
    }
};
}

bool convert(const Space& r, BigInt k, Shape& out, const Matrix& trace) {
    const auto n=r.m[0].size();
    Matrix m=r.m[0];
    for (size_t i=0;i<n;++i)
        for (size_t j=0;j<n;++j)
            m[i][j] += k*(r.m[1][i][j]+k*r.m[2][i][j]);
    Relations rel{n,trace,{},{}};
    Row power(n);
    power[0]=1;
    BigInt divisor=1;
    for (size_t i=0;i<=n;++i) {
        auto v=rel.row(power);
        v[n+i]=divisor;
        if (rel.dependent(v)) {
            out.f=prim(Poly(Row(v.begin()+n,v.end()-1)));
            break;
        }
        power=apply_map(m,power);
        divisor=divisor*r.d;
    }
    std::array<BigInt,3> den;
    out.d=1;
    for (size_t i=0;i<3;++i) {
        auto v=rel.row(r.m[i][0]);
        v.back()=r.d;
        if (!rel.dependent(v)) return false;
        den[i]=v.back();
        out.p[i]=-Poly(Row(v.begin()+n,v.end()-1));
        out.d=lcm(out.d,den[i]);
    }
    for (size_t i=0;i<3;++i)
        out.p[i]=out.p[i]*(out.d/den[i]);
    out.k=std::move(k);
    return true;
}
} // namespace algebra::detail
