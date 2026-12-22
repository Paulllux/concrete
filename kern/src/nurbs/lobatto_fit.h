#pragma once
// Interpolation on Lobatto points in the Bernstein basis (degree 10).
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::nurbs::fitting {
constexpr int degree=10;
using RowPoles=std::array<P,degree+1>;
struct Interpolation {
    double t[degree+1],m[degree+1][degree+1]{},inv[degree+1][degree+1]{};
    Interpolation() {
        for (int i=0;i<=degree;++i) {
            t[i]=.5*(1-dmath::cos(pi*i/degree));
            inv[i][i]=m[i][0]=1;
            for (int k=1;k<=degree;++k) {
                for (int j=k;j>=1;--j) m[i][j]+=t[i]*(m[i][j-1]-m[i][j]);
                m[i][0]*=1-t[i];
            }
        }
        for (int i=0;i<=degree;++i) {
            double d=m[i][i];
            require(d>1e-9,"unstable interpolation in the Bernstein basis");
            for (int j=0;j<=degree;++j) {
                m[i][j]/=d;
                inv[i][j]/=d;
            }
            for (int h=0;h<=degree;++h) if (h!=i) {
                double f=m[h][i];
                for (int j=0;j<=degree;++j) {
                    m[h][j]-=f*m[i][j];
                    inv[h][j]-=f*inv[i][j];
                }
            }
        }
    }
    RowPoles fit(const RowPoles& p) const {
        RowPoles q{};
        for (int i=0;i<=degree;++i) {
            q[i]=p[0];
            for (int j=1;j<=degree;++j) q[i]=q[i]+(p[j]-p[0])*inv[i][j];
        }
        return q;
    }
};
}
