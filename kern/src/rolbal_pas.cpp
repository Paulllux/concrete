#include "rolbal.h"
#include <array>
#include <cmath>
#include <map>

// Kubische C2-interpolatie op gelijke knopen (zie rolbal.h).
namespace wkern::rolbal {
namespace {
int vak(const Rij& k,double u) {
    int n=int(k.size())-5;
    if (u>=k[n+1]) return n;
    if (u<=k[3]) return 3;
    int lo=3,hi=n+1;
    while (hi-lo>1) { int m=(lo+hi)/2; if (u<k[m]) hi=m; else lo=m; }
    return lo;
}
void basis(const Rij& k,int s,double u,double N[4]) {
    double links[4],rechts[4];
    N[0]=1;
    for (int j=1;j<=3;++j) {
        links[j]=u-k[s+1-j]; rechts[j]=k[s+j]-u;
        double rest=0;
        for (int r=0;r<j;++r) {
            double t=N[r]/(rechts[r+1]+links[j-r]);
            N[r]=rest+rechts[r+1]*t;
            rest=links[j-r]*t;
        }
        N[j]=rest;
    }
}
}

Pasvorm pas_kubisch(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                    double tol,int n,int nmax) {
    std::map<double,std::vector<double>> geheugen;
    auto F=[&](double u)->const std::vector<double>& {
        auto it=geheugen.find(u);
        if (it!=geheugen.end()) return it->second;
        return geheugen.emplace(u,f(u)).first->second;
    };
    n=std::max(n,2);
    for (;;n*=2) {
        const int m=n+3;
        Rij k(4,0.);
        for (int i=1;i<n;++i) k.push_back(double(i)/n);
        for (int i=0;i<4;++i) k.push_back(1.);
        // Knopen plus een punt midden in het eerste en het laatste vak (Schoenberg-Whitney).
        std::vector<double> u{0,.5/n};
        for (int i=1;i<n;++i) u.push_back(double(i)/n);
        u.push_back(1-.5/n);
        u.push_back(1);
        const int D=int(F(0).size());
        std::vector<std::array<double,7>> A(m);
        std::vector<std::vector<double>> b(m);
        for (int j=0;j<m;++j) {
            A[j].fill(0);
            int s=vak(k,u[j]);
            double N[4];
            basis(k,s,u[j],N);
            for (int q=0;q<4;++q) A[j][s-3+q-j+3]=N[q];
            b[j]=F(u[j]);
        }
        // Totaal positieve bandmatrix: eliminatie zonder spilkeuze.
        for (int p=0;p<m;++p) {
            double spil=A[p][3];
            eis(std::abs(spil)>1e-300,"afronden: singuliere interpolatie");
            for (int r=p+1;r<=std::min(m-1,p+3);++r) {
                double fct=A[r][p-r+3]/spil;
                if (fct==0) continue;
                for (int c=p;c<=std::min(m-1,p+3);++c) A[r][c-r+3]-=fct*A[p][c-p+3];
                for (int d=0;d<D;++d) b[r][d]-=fct*b[p][d];
            }
        }
        for (int p=m-1;p>=0;--p) {
            for (int c=p+1;c<=std::min(m-1,p+3);++c) for (int d=0;d<D;++d) b[p][d]-=A[p][c-p+3]*b[c][d];
            for (int d=0;d<D;++d) b[p][d]/=A[p][3];
        }
        double fout=0;
        for (int j=0;j+1<m;++j) for (double w:{.25,.5,.75}) {
            double um=u[j]+(u[j+1]-u[j])*w;
            int s=vak(k,um);
            double N[4];
            basis(k,s,um,N);
            std::vector<double> v(D,0.);
            for (int q=0;q<4;++q) for (int d=0;d<D;++d) v[d]+=N[q]*b[s-3+q][d];
            fout=std::max(fout,afstand(F(um),v));
        }
        if (fout<=tol || n>=nmax) return {k,b,fout};
    }
}
}

// Interpolatie van graad p (oneven) op gelijke knopen in de Grevillepunten, met het aantal vakken
// verdubbeld tot de gemeten fout binnen tol valt. Een hoge graad met weinig vakken geeft een
// vlak dat tot de (p-1)-de afgeleide doorloopt: de randkwadratuur van een bijgesneden lap ziet
// dan geen knikken in de integrand.
namespace wkern::rolbal {
namespace {
int vak_p(const Rij& k,int p,double u) {
    int n=int(k.size())-p-2;
    if (u>=k[n+1]) return n;
    if (u<=k[p]) return p;
    int lo=p,hi=n+1;
    while (hi-lo>1) { int m=(lo+hi)/2; if (u<k[m]) hi=m; else lo=m; }
    return lo;
}
void basis_p(const Rij& k,int p,int s,double u,std::vector<double>& N) {
    std::vector<double> links(p+1),rechts(p+1);
    N.assign(p+1,0.);
    N[0]=1;
    for (int j=1;j<=p;++j) {
        links[j]=u-k[s+1-j]; rechts[j]=k[s+j]-u;
        double rest=0;
        for (int r=0;r<j;++r) {
            double t=N[r]/(rechts[r+1]+links[j-r]);
            N[r]=rest+rechts[r+1]*t;
            rest=links[j-r]*t;
        }
        N[j]=rest;
    }
}
}

Pasvorm pas_graad(const std::function<std::vector<double>(double)>& f,
                  const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                  double tol,int p,int n,int nmax) {
    eis(p>=1,"afronden: graad van de pasvorm");
    std::map<double,std::vector<double>> geheugen;
    auto F=[&](double u)->const std::vector<double>& {
        auto it=geheugen.find(u);
        if (it!=geheugen.end()) return it->second;
        return geheugen.emplace(u,f(u)).first->second;
    };
    n=std::max(n,1);
    for (;;n*=2) {
        const int m=n+p,B=p; // m coëfficiënten, halve bandbreedte p
        Rij k(p+1,0.);
        for (int i=1;i<n;++i) k.push_back(double(i)/n);
        for (int i=0;i<=p;++i) k.push_back(1.);
        std::vector<double> u(m);
        for (int j=0;j<m;++j) {
            double s=0;
            for (int i=1;i<=p;++i) s+=k[j+i];
            u[j]=std::clamp(s/p,0.,1.);
        }
        const int D=int(F(0).size());
        std::vector<std::vector<double>> A(m,std::vector<double>(2*B+1,0.));
        std::vector<std::vector<double>> b(m);
        std::vector<double> N;
        for (int j=0;j<m;++j) {
            int s=vak_p(k,p,u[j]);
            basis_p(k,p,s,u[j],N);
            for (int q=0;q<=p;++q) {
                int c=s-p+q;
                eis(std::abs(c-j)<=B,"afronden: band van de pasvorm");
                A[j][c-j+B]=N[q];
            }
            b[j]=F(u[j]);
        }
        // Totaal positieve collocatiematrix: eliminatie zonder spilkeuze.
        for (int r=0;r<m;++r) {
            double spil=A[r][B];
            eis(std::abs(spil)>1e-300,"afronden: singuliere interpolatie");
            for (int q=r+1;q<=std::min(m-1,r+B);++q) {
                double fct=A[q][r-q+B]/spil;
                if (fct==0) continue;
                for (int c=r;c<=std::min(m-1,r+B);++c) A[q][c-q+B]-=fct*A[r][c-r+B];
                for (int d=0;d<D;++d) b[q][d]-=fct*b[r][d];
            }
        }
        for (int r=m-1;r>=0;--r) {
            for (int c=r+1;c<=std::min(m-1,r+B);++c) for (int d=0;d<D;++d) b[r][d]-=A[r][c-r+B]*b[c][d];
            for (int d=0;d<D;++d) b[r][d]/=A[r][B];
        }
        double fout=0;
        for (int j=0;j+1<m;++j) for (double w:{.25,.5,.75}) {
            double um=u[j]+(u[j+1]-u[j])*w;
            int s=vak_p(k,p,um);
            basis_p(k,p,s,um,N);
            std::vector<double> v(D,0.);
            for (int q=0;q<=p;++q) for (int d=0;d<D;++d) v[d]+=N[q]*b[s-p+q][d];
            fout=std::max(fout,afstand(F(um),v));
        }
        if (fout<=tol || n>=nmax) return {k,b,fout,p};
    }
}
}

namespace wkern::rolbal {
Pasvorm pas_stukken(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& afstand,
                    double tol,int p,const std::vector<double>& breuken,double smal) {
    eis(breuken.size()>=2 && breuken.front()==0 && breuken.back()==1,"afronden: breukpunten van de pasvorm");
    Pasvorm uit;
    uit.g=p;
    for (std::size_t i=0;i+1<breuken.size();++i) {
        const double a=breuken[i],b=breuken[i+1];
        eis(b>a,"afronden: lege deelpasvorm");
        auto d=pas_graad([&](double v) { return f(v<=0?a:v>=1?b:a+(b-a)*v); },afstand,tol,p,b-a<smal?1:2);
        uit.fout=std::max(uit.fout,d.fout);
        if (i==0) {
            for (int j=0;j<=p;++j) uit.knopen.push_back(a);
            uit.polen=d.polen;
        } else {
            for (int j=0;j<p;++j) uit.knopen.push_back(a); // C0-naad: knoop p keer
            uit.polen.insert(uit.polen.end(),d.polen.begin()+1,d.polen.end());
        }
        for (std::size_t j=p+1;j+p+1<d.knopen.size();++j) uit.knopen.push_back(a+(b-a)*d.knopen[j]);
    }
    for (int j=0;j<=p;++j) uit.knopen.push_back(1.);
    eis(uit.knopen.size()==uit.polen.size()+p+1,"afronden: knopen en polen van de pasvorm");
    return uit;
}
}
