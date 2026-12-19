#pragma once
// Gecompenseerd Horner-schema (Langlois en Louvet) met getrouwheidstoets, voor het teken van een veelterm.
#include "filter.h"
#include "veelterm.h"

// IEEE binary64 naar dichtstbij, geleidelijke onderloop en /fp:strict.
namespace algebra::horner {
using std::abs;
constexpr double u=0x1p-53;
constexpr int maximum=16;
struct Uitkomst {
    double r=0, beta=filter::oneindig;
    bool getrouw=false;
};

// Alle niet-nulle doubles met exponent e zijn veelvouden van 2^(e-53).
inline int fractiebits(double v) {
    if (!v) return 0;
    int e;
    std::frexp(v,&e);
    return (std::max)(0,53-e);
}

// Langlois en Louvet, algoritme 7. De coëfficiënten staan in
// stijgende volgorde. Bij bereikproblemen is beta oneindig.
inline Uitkomst CompHornerIsFaithful(const double* a,int n,double x) {
    if (n<1 || n>maximum || !(abs(x)<=0x1p24)) return {};
    double kleinste=1;
    for (int i=0;i<=n;++i) {
        if (!(abs(a[i])<=0x1p384)) return {};
        if (a[i]) kleinste=(std::min)(kleinste,abs(a[i]));
    }
    // Ook alle resttermen liggen op dit rooster, zie HORNER8.md.
    if (fractiebits(kleinste)+n*fractiebits(x)>952) return {};
    double s=a[n],c=0,b=0;
    for (int j=n;j-->0;) {
        const double p=s*x,pi=std::fma(s,x,-p);
        double sigma;
        s=filter::som(p,a[j],sigma);
        c=c*x+(pi+sigma);
        b=b*abs(x)+(abs(pi)+abs(sigma));
    }
    double e;
    const double r=filter::som(s,c,e),ku=(2*n-1)*u;
    const double gamma=ku/(1-ku);
    const double alpha=(gamma*b)/(1-2*(n+1)*u);
    const double beta=(alpha+abs(e))/(1-2*u);
    return {r,beta,alpha<(.5*u)*abs(r)};
}

struct Schijf { double h,e; };
enum class Trap { twijfel, dubbel, horner };
struct Antwoord { int teken=0; Trap trap=Trap::twijfel; };

// De getrouwheidsvlag gaat alleen over de hoge delen. De rest van iedere
// coëfficiënt en van het argument telt apart mee in de tekenbeslissing.
template<class Lees> inline Antwoord teken(int n,Lees lees,Schijf x) {
    if (n<1 || n>maximum || !(abs(x.h)<=0x1p24 && x.e>=0 && x.e<=0x1p24)) return {};
    const double breedte=abs(x.h)+x.e;
    double a[maximum+1],s=0,norm=0,fout=0;
    for (int j=n;j>=0;--j) {
        auto w=lees(j);
        if (!(abs(w.h)<=0x1p384 && w.e>=0 && w.e<=0x1p384)) return {};
        a[j]=w.h;
        s=s*x.h+w.h;
        fout=(breedte*fout+x.e*norm)+w.e;
        norm=norm*abs(x.h)+abs(w.h);
    }
    // gamma_32 < 2^-47. Extra ruime inflatie voor de berekening van
    // de invoerfout en de absolute rest bij geleidelijke onderloop.
    constexpr double marge=1+0x1p-44;
    if (abs(s)>marge*(fout+0x1p-47*norm)+0x1p-560)
        return {s>0?1:-1,Trap::dubbel};
    auto v=CompHornerIsFaithful(a,n,x.h);
    const double onder=v.getrouw ? (1-4*u)*abs(v.r) : abs(v.r)-v.beta;
    if (onder>marge*fout+0x1p-560)
        return {v.r>0?1:-1,Trap::horner};
    return {};
}

inline Antwoord teken(const Poly& p,Schijf x) {
    return teken(p.graad(),[&](int i) {
        const double a=p[i].benadering();
        // Geheel::benadering kapt na 53 significante bits af.
        return Schijf{a,abs(a)<0x1p53 ? 0 : abs(a)*0x1p-52};
    },x);
}

// De teller en noemer zijn naar nul afgekapt, de deling is afgerond.
// Beperk eerst het bereik zodat ook de kleinste straal normaal blijft.
inline Schijf punt(const Breuk& q) {
    const double t=q.t.benadering(),d=q.n.benadering();
    if (!(abs(t)<=0x1p384 && d<=0x1p384)) return {0,filter::oneindig};
    double x=t/d;
    return {x,abs(x)*0x1p-49};
}
}
