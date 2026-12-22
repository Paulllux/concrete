#pragma once
// Krawczyk test for a square system g(y) = 0 in N unknowns (Krawczyk 1969; Moore, Kearfott and Cloud,
// "Introduction to Interval Analysis", sec. 8.2).
//
// With X = [y - r, y + r], Y ~ J(y)^-1 and J_X an enclosure of the Jacobian over X:
//     K(X) = y - Y g(y) + (I - Y J_X)(X - y).
// If K(X) lies in the interior of X, g has exactly one zero in X (existence and uniqueness). The patches of the
// kernel have no interval arithmetic: J_X is here the envelope of the Jacobian at the corners and the middle of
// X (central differences), widened by the measured spread and the noise of the differences. That is a numerical
// envelope, not a rigorous one: the box is so small (r ~ 1e-6) that J is linear there to second order.
#include <array>
#include <cmath>
#include <algorithm>

namespace wkern::certain {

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

// Jacobian with central differences, step h.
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

// Newton with a damped step (at most max_step per component). True if |step| < tol.
template<int N,class G> bool newton(const G& g,Vec<N>& y,double h,double max_step=.02,double tol=1e-13,int max=60) {
    for(int it=0;it<max;++it) {
        Mat<N> J=jacobi<N>(g,y,h),Y;
        if(!inverse<N>(J,Y)) return false;
        Vec<N> r=g(y),d{};
        double large=0;
        for(int i=0;i<N;++i) {for(int k=0;k<N;++k) d[i]-=Y[i][k]*r[k];large=std::max(large,std::abs(d[i]));}
        if(!std::isfinite(large)) return false;
        const double s=large>max_step?max_step/large:1;
        for(int i=0;i<N;++i) y[i]+=s*d[i];
        if(large<tol) return true;
    }
    return false;
}

// Krawczyk test on X = [y - r, y + r]. noise: absolute uncertainty of g at a point.
template<int N,class G> bool krawczyk(const G& g,const Vec<N>& y,double r,double h,double noise) {
    Mat<N> J0=jacobi<N>(g,y,h),Y;
    if(!inverse<N>(J0,Y)) return false;
    Mat<N> lo=J0,hi=J0;
    for(int angle=0;angle<(1<<N);++angle) {
        Vec<N> z=y;
        for(int k=0;k<N;++k) z[k]+=(angle>>k&1)?r:-r;
        Mat<N> J=jacobi<N>(g,z,h);
        for(int i=0;i<N;++i) for(int k=0;k<N;++k) {lo[i][k]=std::min(lo[i][k],J[i][k]);hi[i][k]=std::max(hi[i][k],J[i][k]);}
    }
    // widen: spread and the noise of the difference (noise/h)
    for(int i=0;i<N;++i) for(int k=0;k<N;++k) {
        const double w=hi[i][k]-lo[i][k],e=.5*w+2*noise/h;
        lo[i][k]-=e;hi[i][k]+=e;
    }
    Vec<N> gy=g(y);
    for(int i=0;i<N;++i) {
        double mid=0,radius=0;
        for(int k=0;k<N;++k) {mid+=Y[i][k]*gy[k];radius+=std::abs(Y[i][k])*noise;}
        double sum=std::abs(mid)+radius;
        for(int j=0;j<N;++j) {
            // (I - Y J_X)_ij as interval
            double a=(i==j),b=(i==j);
            for(int k=0;k<N;++k) {
                const double p=Y[i][k]*lo[k][j],q=Y[i][k]*hi[k][j];
                a-=std::max(p,q);b-=std::min(p,q);
            }
            sum+=std::max(std::abs(a),std::abs(b))*r;
        }
        if(!(sum<r)) return false;
    }
    return true;
}

}
