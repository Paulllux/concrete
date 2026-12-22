// A rational patch that is a piece of a right circular cylinder, read as that cylinder where that decides an intersection: two
// cylinders of equal radius with crossing axes touch in two points, where marching stops and only the closed form of the two ellipses
// goes on (Steinmetz, boolean/patches.cpp). Sources: proeven/kern/literatuur/booleans.md section "Round patches".
//
// A circle has no exact NURBS with doubles as poles and weights (cos 45 degrees), so the poles say which cylinder is meant only up to
// their rounding. Of the cylinders that close to the patch the one with the shortest decimal numbers is taken, and the distance of the
// whole patch to it is bounded by the Bernstein coefficients of |P - c|^2 - r^2: at most a few units in the last place of the poles.
#include "boolean/patches.h"
#include "core/types.h"
#include "exact/orientation.h"
#include "core/libm.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>

namespace wkern::patches {
using nurbs::Analytic;
using nurbs::Solid;
using free11::P;
using free11::Patch;
namespace {
constexpr double ulp=2.220446049250313e-16;

// The decimal number with the fewest digits within d of x.
double shortest(double x,double d) {
    for (double p=1;p<=1e12;p*=10) {
        const double y=std::round(x*p)/p;
        if (std::abs(y-x)<=d) return y==0?0.:y;
    }
    return x;
}
double binomial(int n,int k) {
    double b=1;
    for (int i=1;i<=k;++i) b=b*(n+1-i)/i;
    return b;
}
}

std::optional<Analytic> cylinder_of(const Patch& l) {
    if (l.p.empty() || l.ku.size()!=std::size_t(2*(l.gu+1)) || l.kv.size()!=std::size_t(2*(l.gv+1))) return std::nullopt;
    // The profile, and the direction in which the patch is extruded: the same step for every pole, with equal weights.
    for (bool along_v:{true,false}) {
        const int m=along_v?l.gu:l.gv;
        if ((along_v?l.gv:l.gu)!=1 || m<2 || m>6) continue;
        std::vector<P> q;
        std::vector<double> w;
        const P step=along_v?l.p[0][1]-l.p[0][0]:l.p[1][0]-l.p[0][0];
        const double length=norm(step);
        if (!(length>0)) return std::nullopt;
        double size=0;
        bool extruded=true;
        for (int i=0;i<=m;++i) {
            const P a=along_v?l.p[i][0]:l.p[0][i],b=along_v?l.p[i][1]:l.p[1][i];
            const double wa=along_v?l.w[i][0]:l.w[0][i],wb=along_v?l.w[i][1]:l.w[1][i];
            size=std::max({size,norm(a),norm(b)});
            extruded=extruded && wa==wb && wa>0 && norm(b-a-step)<=8*ulp*size;
            q.push_back(a); w.push_back(wa);
        }
        if (!extruded) continue;
        const P z=step/length;
        // The circle through the two ends and the middle of the profile, seen along the axis.
        P middle{};
        double total=0;
        for (int i=0;i<=m;++i) { const double b=binomial(m,i)*w[std::size_t(i)]; middle=middle+q[std::size_t(i)]*b; total+=b; }
        const P a=q.front();
        auto flat=[&](P x) { x=x-a; return x-z*dot(x,z); };
        const P s=flat(middle/total),t=flat(q.back()),n=cross(s,t);
        if (!(dot(n,n)>1e-12*dot(s,s)*dot(t,t))) return std::nullopt;
        Analytic y;
        y.kind=1; y.z=z;
        y.o=a+(cross(t,n)*dot(s,s)+cross(n,s)*dot(t,t))/(2*dot(n,n));
        const double e=32*ulp*size;
        y.r=shortest(norm(flat(y.o)),e);
        y.o={shortest(y.o.x,e),shortest(y.o.y,e),shortest(y.o.z,e)};
        const P h=std::abs(z.x)<.9?P{1,0,0}:P{0,1,0},x=h-z*dot(h,z);
        y.x=x/norm(x);
        // The bound of | |P - c| - r | over the whole patch.
        for (int k=0;k<=2*m;++k) {
            double sum=0,weight=0;
            for (int i=std::max(0,k-m);i<=std::min(k,m);++i) {
                const int j=k-i;
                const P u=q[std::size_t(i)]-y.o,v=q[std::size_t(j)]-y.o;
                const double b=binomial(m,i)*binomial(m,j)*w[std::size_t(i)]*w[std::size_t(j)];
                sum+=b*(dot(u-z*dot(u,z),v-z*dot(v,z))-y.r*y.r);
                weight+=b;
            }
            if (!(std::abs(sum)<=2*y.r*e*weight)) return std::nullopt;
        }
        return y;
    }
    return std::nullopt;
}

std::optional<Solid> round_patches(const Solid& g,const Solid& other) {
    std::optional<Solid> out;
    std::optional<std::vector<Analytic>> across; // the cylinders of the other solid, once they are needed
    for (std::size_t i=0;i<g.fields.size();++i) {
        const auto& v=g.fields[i];
        if (v.analytic || !v.patch.gu) continue;
        const auto own=cylinder_of(v.patch);
        if (!own) continue;
        if (!across) {
            across.emplace();
            for (auto& w:other.fields) {
                if (w.analytic) { if (w.analytic->kind==1) across->push_back(*w.analytic); }
                else if (w.patch.gu) if (auto c=cylinder_of(w.patch)) across->push_back(*c);
            }
        }
        if (std::none_of(across->begin(),across->end(),[&](const Analytic& c) { return equal_crossing(*own,c); })) continue;
        if (!out) out=g;
        auto a=std::make_shared<Analytic>(*own);
        const auto j=v.patch(.5,.5);
        a->sense=(dot(cross(j.du,j.dv),j.p-a->o)>0)!=v.around;
        out->fields[i].analytic=a;
        if (environment_set("WKERN_ROUND_TRACE"))
            std::fprintf(stderr,"boolean: patch %zu is a cylinder of radius %.17g about (%.17g,%.17g,%.17g)\n",i,a->r,a->o.x,a->o.y,a->o.z);
    }
    return out;
}

bool equal_crossing(const Analytic& a,const Analytic& b) {
    if (a.kind!=1 || b.kind!=1 || !(a.r>0) || a.r!=b.r) return false;
    const double za[3]={a.z.x,a.z.y,a.z.z},zb[3]={b.z.x,b.z.y,b.z.z};
    const double oa[3]={a.o.x,a.o.y,a.o.z},ob[3]={b.o.x,b.o.y,b.o.z};
    return !exact::parallel(za,zb) && exact::det_lines(za,zb,oa,ob)==0;
}
}
