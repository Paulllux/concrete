#pragma once
// Interpolatie op Lobatto-punten in de Bernsteinbasis (graad 10).
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs::pasvorm {
constexpr int graad=10;
using RijPolen=std::array<P,graad+1>;
struct Interpolatie {
    double t[graad+1],m[graad+1][graad+1]{},inv[graad+1][graad+1]{};
    Interpolatie() {
        for (int i=0;i<=graad;++i) {
            t[i]=.5*(1-wis::cos(pi*i/graad));
            inv[i][i]=m[i][0]=1;
            for (int k=1;k<=graad;++k) {
                for (int j=k;j>=1;--j) m[i][j]+=t[i]*(m[i][j-1]-m[i][j]);
                m[i][0]*=1-t[i];
            }
        }
        for (int i=0;i<=graad;++i) {
            double d=m[i][i];
            eis(d>1e-9,"instabiele interpolatie in de Bernsteinbasis");
            for (int j=0;j<=graad;++j) {
                m[i][j]/=d;
                inv[i][j]/=d;
            }
            for (int h=0;h<=graad;++h) if (h!=i) {
                double f=m[h][i];
                for (int j=0;j<=graad;++j) {
                    m[h][j]-=f*m[i][j];
                    inv[h][j]-=f*inv[i][j];
                }
            }
        }
    }
    RijPolen pas(const RijPolen& p) const {
        RijPolen q{};
        for (int i=0;i<=graad;++i) {
            q[i]=p[0];
            for (int j=1;j<=graad;++j) q[i]=q[i]+(p[j]-p[0])*inv[i][j];
        }
        return q;
    }
};
}
