// A patch as surface beyond its parameter region: continuation of the first or last cell.
#include "nurbs/nurbs.h"
#include <algorithm>

namespace wkern::nurbs {
namespace {
// The basis of the first or last cell, also slightly outside [0, 1]: the continued polynomial or rational piece
// (for a conic the same conic).
struct SpanBasis {
    int first;
    double b[16]{1},d[16]{};
    SpanBasis(double t,int g,const Row& k) {
        require(g<16,"degree too high");
        const double c=std::clamp(t,0.,1.);
        const int s=int(std::upper_bound(k.begin(),k.end()-g-1,c)-k.begin())-1;
        first=s-g;
        for (int h=1;h<=g;++h) {
            double over=0,prior=0;
            for (int j=0;j<h;++j) {
                const double a=k[s+j+1-h],z=k[s+j+1];
                const double q=b[j]/(z-a);
                b[j]=over+(z-t)*q;
                over=(t-a)*q;
                if (h==g) d[j]=g*(prior-q);
                prior=q;
            }
            b[h]=over;
            if (h==g) d[h]=g*prior;
        }
    }
};
}

// The patch as surface beyond its parameter region: the first or last cell continued in every direction (the
// polynomial or rational piece of that cell; within [0, 1] equal to the patch).
Jet continued_patch(const Patch& l,double u,double v) {
    SpanBasis a(u,l.gu,l.ku),b(v,l.gv,l.kv);
    P s,su,sv;
    double h=0,hu=0,hv=0;
    for (int i=0;i<=l.gu;++i) {
        P r,rv;
        double z=0,zv=0;
        for (int j=0;j<=l.gv;++j) {
            const P q=l.p[a.first+i][b.first+j];
            const double k=l.w[a.first+i][b.first+j];
            const double t=k*b.b[j],tv=k*b.d[j];
            z+=t; zv+=tv;
            r=r+q*t; rv=rv+q*tv;
        }
        h+=z*a.b[i]; hu+=z*a.d[i]; hv+=zv*a.b[i];
        s=s+r*a.b[i]; su=su+r*a.d[i]; sv=sv+rv*a.b[i];
    }
    require(h>0,"patch degenerate outside its region");
    s=s/h;
    return {s,(su-s*hu)/h,(sv-s*hv)/h};
}
// A patch slightly outside its parameter region: a trim edge that runs just outside the patch of a trimmed
// surface between its samples. Only for small excesses.
Jet outer_patch(const Patch& l,double u,double v) {
    require(u>=-1e-3 && u<=1+1e-3 && v>=-1e-3 && v<=1+1e-3,"far outside the parameter region");
    return continued_patch(l,u,v);
}
}
