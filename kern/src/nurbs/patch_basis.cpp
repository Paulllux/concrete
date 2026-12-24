#include "core/instr.h"
#include "core/lanes.h"
#include "nurbs/nurbs.h"
#include "core/libm.h"

namespace wkern::free11 {
namespace {

void direction(int g,const Row& k,std::size_t n) {
    require(g>=1 && g<=15 && n>std::size_t(g) && n<=1024 && k.size()==n+g+1,
        "invalid degree or number of knots");
    require(k[g]==0 && k[n]==1 && std::is_sorted(k.begin(),k.end()),"invalid knot interval");
    for (std::size_t i=0;i<k.size();++i) {
        require(k[i]>=0 && k[i]<=1,"no clamped knots");
        if (i && k[i]>k[i-1]) require(k[i]-k[i-1]>=1e-6,"knot distance too small");
        if (i && i<n) require(k[i]<k[i+g],"knot multiplicity too high");
    }
}

// Local Cox-de Boor basis. The last elevation step also gives the derivatives via the differences of two bases
// of degree g-1. The span: the first knot in [0, n) greater than t (as std::upper_bound), minus one. First the
// span of the previous evaluation with the same knots (Newton and quadrature mostly stay in the same span),
// then halving without jumps; both give exactly the same span.
struct Prev { const double* k=nullptr; std::size_t n=0; int s=-1; };
thread_local Prev prev_cell[2]; // per direction (u, v) of the patch
int cell_of(const Row& k,std::size_t n,double t,int direction) {
    Prev& prior=prev_cell[direction];
    const double* a=k.data();
    if (prior.k==a && prior.n==n) {
        const int s=prior.s;
        if (s>=0 && a[s]<=t && (std::size_t(s)+1==n || a[s+1]>t)) return s;
    }
    std::size_t lo=0,m=n;
    while (m>1) {
        const std::size_t half=m/2;
        lo=a[lo+half]<=t?lo+half:lo;
        m-=half;
    }
    const int s=int(lo+(a[lo]<=t))-1;
    prior.k=a; prior.n=n; prior.s=s;
    return s;
}
struct Base {
    int first;
    double b[16],d[16];   // only b[0..g] and d[0..g] are read (and set below)
    Base(double t,int g,const Row& k,int direction=0) {
        b[0]=1; d[0]=0;
        require(t>=-1e-14 && t<=1+1e-14,"outside the parameter region");
        t=std::clamp(t,0.,1.);
        const int s=cell_of(k,k.size()-std::size_t(g)-1,t,direction);
        first=s-g;
        if (g==0) return;
        for (int h=1;h<g;++h) {
            double over=0;
            for (int j=0;j<h;++j) {
                const double a=k[s+j+1-h],z=k[s+j+1];
                const double q=b[j]/(z-a);
                b[j]=over+(z-t)*q;
                over=(t-a)*q;
            }
            b[h]=over;
        }
        // The last step also gives the derivatives.
        double over=0,prior=0;
        for (int j=0;j<g;++j) {
            const double a=k[s+j+1-g],z=k[s+j+1];
            const double q=b[j]/(z-a);
            b[j]=over+(z-t)*q;
            over=(t-a)*q;
            d[j]=g*(prior-q);
            prior=q;
        }
        b[g]=over;
        d[g]=g*prior;
    }
};

template<int N> struct Gauss {
    double x[N],w[N];
    Gauss() {
        for (int i=0;i<N/2;++i) {
            double t=dmath::cos(pi*(i+0.75)/(N+0.5));
            for (int j=0;;++j) {
                require(j<16,"Gauss-Legendre does not converge");
                double p=1,q=t;
                for (int k=2;k<=N;++k) {
                    const double r=((2*k-1)*t*q-(k-1)*p)/k;
                    p=q; q=r;
                }
                const double d=N*(p-t*q)/(1-t*t);
                if (instr::abs(q/d)<2e-16) {
                    x[i]=-t; x[N-1-i]=t;
                    w[i]=w[N-1-i]=2/((1-t*t)*d*d);
                    break;
                }
                t-=q/d;
            }
        }
    }
    M sum(double a,double b,const std::function<M(double)>& f) const {
        const double h=(b-a)*0.5;
        M s;
        double rv=0,ra=0;
        auto tally=[](double& sum,double& rest,double t) {
            double y=t-rest;
            double r=sum+y;
            rest=(r-sum)-y;
            sum=r;
        };
        for (int i=0;i<N;++i) {
            const M t=f(a+h*(1+x[i]))*w[i];
            tally(s.v,rv,t.v);
            tally(s.a,ra,t.a);
            // In nested integration the absolute errors of the inner integral count too, also when
            // contributions cancel.
            s.dv+=t.dv+2e-14*instr::abs(t.v);
            s.da+=t.da+2e-14*instr::abs(t.a);
            s.m=s.m+t.m;
            s.dm+=t.dm+2e-14*M::sum(t.m);
        }
        require(std::isfinite(s.a) && std::isfinite(s.v),"invalid integrand");
        return s*h;
    }
};

template<int N,int H=2*N>
M split(double a,double b,const std::function<M(double)>& f,int depth,double abs_target) {
    static const Gauss<N> low;
    static const Gauss<H> high;
    const M l=low.sum(a,b,f);
    M h=high.sum(a,b,f);
    auto good=[&](double x,double y) { return instr::abs(x-y)<=abs_target+2e-13*instr::abs(y); };
    const bool moments=!(moment_scale>0) || (good(l.m.x,h.m.x) && good(l.m.y,h.m.y) && good(l.m.z,h.m.z));
    if (good(l.a,h.a) && good(l.v,h.v) && moments) {
        h.dv+=2*instr::abs(h.v-l.v);
        h.da+=2*instr::abs(h.a-l.a);
        h.dm+=2*M::sum(h.m-l.m);
        return h;
    }
    require(depth<18,"Gauss-Legendre error target not reached");
    const double m=(a+b)*0.5;
    return split<N,H>(a,m,f,depth+1,abs_target/2)+split<N,H>(m,b,f,depth+1,abs_target/2);
}

}

M integral(double a,double b,const std::function<M(double)>& f) {
    return a==b ? M{} : split<quad_order>(a,b,f,0,2e-14);
}

M high_integral(const std::function<M(double)>& f) {
    // Smooth patches of high degree. More points per cell save many rejected parent cells, with the same error
    // check and halving.
    return split<5*quad_order,7*quad_order>(0,1,f,0,2e-14);
}

void Patch::check() const {
    direction(gu,ku,p.size());
    direction(gv,kv,p.front().size());
    require(w.size()==p.size(),"no weights");
    for (std::size_t i=0;i<p.size();++i) {
        require(p[i].size()==p.front().size() && w[i].size()==p[i].size(),"irregular control net");
        for (std::size_t j=0;j<p[i].size();++j) {
            require(w[i][j]>=1e-4 && w[i][j]<=1e4,"weight of a patch outside 1e-4 to 1e4");
            require(norm(p[i][j])<=1e4,"a patch reaches further than 10000 from the origin");
        }
    }
}

// The same operations in the same order as
//     t = k b[j], tv = k d[j];  z += t;  zv += tv;  r = r + q t;  rv = rv + q tv
//     h += z a.b[i];  hu += z a.d[i];  hv += zv a.b[i];  s = s + r a.b[i];  su = su + r a.d[i];  sv = sv + rv a.b[i]
//     s = s / h;  su = (su - s hu) / h;  sv = (sv - s hv) / h
// but two numbers at a time: (x, y) and (z, weight), with 1 as fourth coordinate of the pole (1 t = t exactly). IEEE 754 rounds
// every lane separately: bit for bit the same result.
Jet Patch::operator()(double u,double v) const {
    using lanes::Two;
    struct Sum { Two xy,zh; };
    Base a(u,gu,ku,0),b(v,gv,kv,1);
    Sum s,su,sv;
    const auto add=[](Sum& to,const Two& xy,const Two& zh,const Two& k) { to.xy=to.xy+xy*k; to.zh=to.zh+zh*k; };
    for (int i=0;i<=gu;++i) {
        const P* row=p[std::size_t(a.first+i)].data()+b.first;
        const double* wrij=w[std::size_t(a.first+i)].data()+b.first;
        Sum r,rv;
        for (int j=0;j<=gv;++j) {
            const Two q_xy=Two::load(&row[j].x),q_z1(row[j].z,1.0);
            const Two both=Two(wrij[j])*Two(b.b[j],b.d[j]);
            add(r,q_xy,q_z1,both.low());
            add(rv,q_xy,q_z1,both.high());
        }
        add(s,r.xy,r.zh,a.b[i]);
        add(su,r.xy,r.zh,a.d[i]);
        add(sv,rv.xy,rv.zh,a.b[i]);
    }
    const Two h=s.zh.high(),hu=su.zh.high(),hv=sv.zh.high();
    s={s.xy/h,s.zh/h};
    su={(su.xy-s.xy*hu)/h,(su.zh-s.zh*hu)/h};
    sv={(sv.xy-s.xy*hv)/h,(sv.zh-s.zh*hv)/h};
    const auto point=[](const Sum& q) { return P{q.xy.low(),q.xy.high(),q.zh.low()}; };
    return {point(s),point(su),point(sv)};
}

Patch part(const Patch& l,double umin,double vmin) {
    require(l.p.size()==std::size_t(l.gu+1) && l.p.front().size()==std::size_t(l.gv+1) &&
        umin>=0 && umin<1 && vmin>=0 && vmin<1,"no rectangular Bezier trim");
    Patch r=l;
    // The right diagonal of de Casteljau, in homogeneous coordinates.
    auto mix=[&](int i,int j,int k,int h,double t) {
        const double a=(1-t)*r.w[i][j],b=t*r.w[k][h];
        r.p[i][j]=(r.p[i][j]*a+r.p[k][h]*b)/(a+b);
        r.w[i][j]=a+b;
    };
    if (umin>0) for (int n=r.gu;n;--n)
        for (int i=0;i<n;++i) for (int j=0;j<=r.gv;++j) mix(i,j,i+1,j,umin);
    if (vmin>0) for (int n=r.gv;n;--n)
        for (int i=0;i<=r.gu;++i) for (int j=0;j<n;++j) mix(i,j,i,j+1,vmin);
    return r;
}

}

namespace wkern::nurbs {
double Curve::weight(double t) const {
    free11::Base a(t,g,k);
    double h=0;
    for (int i=0;i<=g;++i) h+=a.b[i]*w[a.first+i];
    return h;
}
// Relative to the first pole of the span: a coordinate shared by all poles of the span comes out exactly (an
// edge in the plane y = 730 stays at 730; the weighted mean of the poles themselves rounds).
std::pair<P,P> Curve::touch(double t) const {
    free11::Base a(t,g,k);
    const P o=p[a.first];
    P s,d;
    double h=0,dh=0;
    for (int i=0;i<=g;++i) {
        int j=a.first+i;
        double b=w[j]*a.b[i],v=w[j]*a.d[i];
        const P q=p[j]-o;
        s=s+q*b; d=d+q*v;
        h+=b; dh+=v;
    }
    return {o+s/h,(d-s*(dh/h))/h};
}
P Curve::operator()(double t) const { return touch(t).first; }
}
