#include "blend/rolling_ball.h"
#include <array>
#include <cmath>
#include <map>

// Interpolation of degree p (odd) on equal knots at the Greville points, with the number of cells doubled until the
// measured error is within tol. A high degree with few cells gives a face continuous up to derivative p-1: the
// boundary quadrature of a trimmed patch then sees no kinks in the integrand.
namespace wkern::rolling_ball {
namespace {
int cell_p(const Row& k,int p,double u) {
    int n=int(k.size())-p-2;
    if (u>=k[n+1]) return n;
    if (u<=k[p]) return p;
    int lo=p,hi=n+1;
    while (hi-lo>1) { int m=(lo+hi)/2; if (u<k[m]) hi=m; else lo=m; }
    return lo;
}
void base_p(const Row& k,int p,int s,double u,std::vector<double>& N) {
    std::vector<double> left(p+1),right(p+1);
    N.assign(p+1,0.);
    N[0]=1;
    for (int j=1;j<=p;++j) {
        left[j]=u-k[s+1-j]; right[j]=k[s+j]-u;
        double rest=0;
        for (int r=0;r<j;++r) {
            double t=N[r]/(right[r+1]+left[j-r]);
            N[r]=rest+right[r+1]*t;
            rest=left[j-r]*t;
        }
        N[j]=rest;
    }
}
}

Fitting fit_degree(const std::function<std::vector<double>(double)>& f,
                  const std::function<double(const std::vector<double>&,const std::vector<double>&)>& distance,
                  double tol,int p,int n,int nmax) {
    require(p>=1,"fillet: degree of the fit");
    std::map<double,std::vector<double>> memory;
    auto F=[&](double u)->const std::vector<double>& {
        auto it=memory.find(u);
        if (it!=memory.end()) return it->second;
        return memory.emplace(u,f(u)).first->second;
    };
    n=std::max(n,1);
    for (;;n*=2) {
        const int m=n+p,B=p; // m coefficients, half bandwidth p
        Row k(p+1,0.);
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
            int s=cell_p(k,p,u[j]);
            base_p(k,p,s,u[j],N);
            for (int q=0;q<=p;++q) {
                int c=s-p+q;
                require(std::abs(c-j)<=B,"fillet: band of the fit");
                A[j][c-j+B]=N[q];
            }
            b[j]=F(u[j]);
        }
        // Totally positive collocation matrix: elimination without pivoting.
        for (int r=0;r<m;++r) {
            double pivot=A[r][B];
            require(std::abs(pivot)>1e-300,"fillet: singular interpolation");
            for (int q=r+1;q<=std::min(m-1,r+B);++q) {
                double fct=A[q][r-q+B]/pivot;
                if (fct==0) continue;
                for (int c=r;c<=std::min(m-1,r+B);++c) A[q][c-q+B]-=fct*A[r][c-r+B];
                for (int d=0;d<D;++d) b[q][d]-=fct*b[r][d];
            }
        }
        for (int r=m-1;r>=0;--r) {
            for (int c=r+1;c<=std::min(m-1,r+B);++c) for (int d=0;d<D;++d) b[r][d]-=A[r][c-r+B]*b[c][d];
            for (int d=0;d<D;++d) b[r][d]/=A[r][B];
        }
        double error=0;
        for (int j=0;j+1<m;++j) for (double w:{.25,.5,.75}) {
            double um=u[j]+(u[j+1]-u[j])*w;
            int s=cell_p(k,p,um);
            base_p(k,p,s,um,N);
            std::vector<double> v(D,0.);
            for (int q=0;q<=p;++q) for (int d=0;d<D;++d) v[d]+=N[q]*b[s-p+q][d];
            error=std::max(error,distance(F(um),v));
        }
        if (error<=tol || n>=nmax) return {k,b,error,p};
    }
}
}

namespace wkern::rolling_ball {
Fitting fit_pieces(const std::function<std::vector<double>(double)>& f,
                    const std::function<double(const std::vector<double>&,const std::vector<double>&)>& distance,
                    double tol,int p,const std::vector<double>& fractions,double narrow) {
    require(fractions.size()>=2 && fractions.front()==0 && fractions.back()==1,"fillet: breaks of the fit");
    Fitting out;
    out.g=p;
    for (std::size_t i=0;i+1<fractions.size();++i) {
        const double a=fractions[i],b=fractions[i+1];
        require(b>a,"fillet: partial fit too short");
        auto d=fit_degree([&](double v) { return f(v<=0?a:v>=1?b:a+(b-a)*v); },distance,tol,p,b-a<narrow?1:2);
        out.error=std::max(out.error,d.error);
        if (i==0) {
            for (int j=0;j<=p;++j) out.knots.push_back(a);
            out.poles=d.poles;
        } else {
            for (int j=0;j<p;++j) out.knots.push_back(a); // C0 seam: knot p times
            out.poles.insert(out.poles.end(),d.poles.begin()+1,d.poles.end());
        }
        for (std::size_t j=p+1;j+p+1<d.knots.size();++j) out.knots.push_back(a+(b-a)*d.knots[j]);
    }
    for (int j=0;j<=p;++j) out.knots.push_back(1.);
    require(out.knots.size()==out.poles.size()+p+1,"fillet: knots and poles of the fit");
    return out;
}
}
