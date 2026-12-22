#pragma once
// Compensated Horner scheme (Langlois and Louvet) with faithfulness test, for the sign of a polynomial.
#include "filter.h"
#include "veelterm.h"

// IEEE binary64, round to nearest, gradual underflow and /fp:strict.
namespace algebra::horner {
using std::abs;
constexpr double u=0x1p-53;
constexpr int maximum=16;
struct Outcome {
    double r=0, beta=filter::infinite;
    bool faithful=false;
};

// All nonzero doubles with exponent e are multiples of 2^(e-53).
inline int fraction_bits(double v) {
    if (!v) return 0;
    int e;
    std::frexp(v,&e);
    return (std::max)(0,53-e);
}

// Langlois and Louvet, algorithm 7. Coefficients in increasing
// order. On range problems beta is infinite.
inline Outcome CompHornerIsFaithful(const double* a,int n,double x) {
    if (n<1 || n>maximum || !(abs(x)<=0x1p24)) return {};
    double smallest=1;
    for (int i=0;i<=n;++i) {
        if (!(abs(a[i])<=0x1p384)) return {};
        if (a[i]) smallest=(std::min)(smallest,abs(a[i]));
    }
    // All remainder terms lie on this grid.
    if (fraction_bits(smallest)+n*fraction_bits(x)>952) return {};
    double s=a[n],c=0,b=0;
    for (int j=n;j-->0;) {
        const double p=s*x,pi=std::fma(s,x,-p);
        double sigma;
        s=filter::sum(p,a[j],sigma);
        c=c*x+(pi+sigma);
        b=b*abs(x)+(abs(pi)+abs(sigma));
    }
    double e;
    const double r=filter::sum(s,c,e),ku=(2*n-1)*u;
    const double gamma=ku/(1-ku);
    const double alpha=(gamma*b)/(1-2*(n+1)*u);
    const double beta=(alpha+abs(e))/(1-2*u);
    return {r,beta,alpha<(.5*u)*abs(r)};
}

struct Disk { double h,e; };
enum class Stage { doubt, is_double, horner };
struct Answer { int sign=0; Stage stage=Stage::doubt; };

// The faithfulness flag covers only the high parts. The rest of each
// coefficient and of the argument counts separately in the sign decision.
template<class Read> inline Answer sign(int n,Read read,Disk x) {
    if (n<1 || n>maximum || !(abs(x.h)<=0x1p24 && x.e>=0 && x.e<=0x1p24)) return {};
    const double width=abs(x.h)+x.e;
    double a[maximum+1],s=0,norm=0,error=0;
    for (int j=n;j>=0;--j) {
        auto w=read(j);
        if (!(abs(w.h)<=0x1p384 && w.e>=0 && w.e<=0x1p384)) return {};
        a[j]=w.h;
        s=s*x.h+w.h;
        error=(width*error+x.e*norm)+w.e;
        norm=norm*abs(x.h)+abs(w.h);
    }
    // gamma_32 < 2^-47. Extra generous inflation for computing the
    // input error and the absolute remainder under gradual underflow.
    constexpr double margin=1+0x1p-44;
    if (abs(s)>margin*(error+0x1p-47*norm)+0x1p-560)
        return {s>0?1:-1,Stage::is_double};
    auto v=CompHornerIsFaithful(a,n,x.h);
    const double lower=v.faithful ? (1-4*u)*abs(v.r) : abs(v.r)-v.beta;
    if (lower>margin*error+0x1p-560)
        return {v.r>0?1:-1,Stage::horner};
    return {};
}

inline Answer sign(const Poly& p,Disk x) {
    return sign(p.degree(),[&](int i) {
        const double a=p[i].approximation();
        // BigInt::approximation truncates after 53 significant bits.
        return Disk{a,abs(a)<0x1p53 ? 0 : abs(a)*0x1p-52};
    },x);
}

// Numerator and denominator are truncated toward zero, the division is rounded.
// Limit the range first so that even the smallest radius stays normal.
inline Disk point(const Fraction& q) {
    const double t=q.t.approximation(),d=q.n.approximation();
    if (!(abs(t)<=0x1p384 && d<=0x1p384)) return {0,filter::infinite};
    double x=t/d;
    return {x,abs(x)*0x1p-49};
}
}
