#pragma once
// Krawczyk-toets voor een vierkant stelsel g(y) = 0 in N onbekenden (Krawczyk 1969; Moore,
// Kearfott en Cloud, "Introduction to Interval Analysis", par. 8.2).
//
// Met X = [y - r, y + r], Y ~ J(y)^-1 en J_X een omhulling van de Jacobiaan over X is
//     K(X) = y - Y g(y) + (I - Y J_X)(X - y).
// Ligt K(X) in het inwendige van X, dan heeft g in X precies een nulpunt (bestaan en
// uniciteit). De lappen van de kern hebben geen intervalrekening: J_X is hier de omhulling
// van de Jacobiaan in de hoeken en het midden van X (centrale verschillen), verruimd met de
// gemeten spreiding en de ruis van de verschillen. Dat is een numerieke omhulling, geen
// rigoureuze: de doos is zo klein (r ~ 1e-6) dat J daar op tweede orde lineair is.
#include <array>
#include <cmath>
#include <algorithm>

namespace wkern::zeker {

template<int N> using Vec = std::array<double,N>;
template<int N> using Mat = std::array<std::array<double,N>,N>;

template<int N> bool inverse(Mat<N> A,Mat<N>& B) {
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) B[i][j]=i==j;
    for(int c=0;c<N;++c) {
        int p=c;
        for(int r=c+1;r<N;++r) if(std::abs(A[r][c])>std::abs(A[p][c])) p=r;
        if(!(std::abs(A[p][c])>0)) return false;
        std::swap(A[p],A[c]);std::swap(B[p],B[c]);
        const double d=A[c][c];
        for(int j=0;j<N;++j){A[c][j]/=d;B[c][j]/=d;}
        for(int r=0;r<N;++r) if(r!=c) {
            const double f=A[r][c];
            if(f==0) continue;
            for(int j=0;j<N;++j){A[r][j]-=f*A[c][j];B[r][j]-=f*B[c][j];}
        }
    }
    return true;
}

// Jacobiaan met centrale verschillen, stap h.
template<int N,class G> Mat<N> jacobi(const G& g,const Vec<N>& y,double h) {
    Mat<N> J{};
    for(int k=0;k<N;++k) {
        Vec<N> a=y,b=y;
        a[k]+=h;b[k]-=h;
        Vec<N> ga=g(a),gb=g(b);
        for(int i=0;i<N;++i) J[i][k]=(ga[i]-gb[i])/(2*h);
    }
    return J;
}

// Newton met een gedempte stap (hoogstens maxstap per component). Waar als |stap| < tol.
template<int N,class G> bool newton(const G& g,Vec<N>& y,double h,double maxstap=.02,double tol=1e-13,int max=60) {
    for(int it=0;it<max;++it) {
        Mat<N> J=jacobi<N>(g,y,h),Y;
        if(!inverse<N>(J,Y)) return false;
        Vec<N> r=g(y),d{};
        double groot=0;
        for(int i=0;i<N;++i) {for(int k=0;k<N;++k) d[i]-=Y[i][k]*r[k];groot=std::max(groot,std::abs(d[i]));}
        if(!std::isfinite(groot)) return false;
        const double s=groot>maxstap?maxstap/groot:1;
        for(int i=0;i<N;++i) y[i]+=s*d[i];
        if(groot<tol) return true;
    }
    return false;
}

// Krawczyk-toets op X = [y - r, y + r]. ruis: absolute onzekerheid van g in een punt.
template<int N,class G> bool krawczyk(const G& g,const Vec<N>& y,double r,double h,double ruis) {
    Mat<N> J0=jacobi<N>(g,y,h),Y;
    if(!inverse<N>(J0,Y)) return false;
    Mat<N> lo=J0,hi=J0;
    for(int hoek=0;hoek<(1<<N);++hoek) {
        Vec<N> z=y;
        for(int k=0;k<N;++k) z[k]+=(hoek>>k&1)?r:-r;
        Mat<N> J=jacobi<N>(g,z,h);
        for(int i=0;i<N;++i) for(int k=0;k<N;++k) {lo[i][k]=std::min(lo[i][k],J[i][k]);hi[i][k]=std::max(hi[i][k],J[i][k]);}
    }
    // verruimen: spreiding en de ruis van het verschil (ruis/h)
    for(int i=0;i<N;++i) for(int k=0;k<N;++k) {
        const double w=hi[i][k]-lo[i][k],e=.5*w+2*ruis/h;
        lo[i][k]-=e;hi[i][k]+=e;
    }
    Vec<N> gy=g(y);
    for(int i=0;i<N;++i) {
        double mid=0,straal=0;
        for(int k=0;k<N;++k) {mid+=Y[i][k]*gy[k];straal+=std::abs(Y[i][k])*ruis;}
        double som=std::abs(mid)+straal;
        for(int j=0;j<N;++j) {
            // (I - Y J_X)_ij als interval
            double a=(i==j),b=(i==j);
            for(int k=0;k<N;++k) {
                const double p=Y[i][k]*lo[k][j],q=Y[i][k]*hi[k][j];
                a-=std::max(p,q);b-=std::min(p,q);
            }
            som+=std::max(std::abs(a),std::abs(b))*r;
        }
        if(!(som<r)) return false;
    }
    return true;
}

}
