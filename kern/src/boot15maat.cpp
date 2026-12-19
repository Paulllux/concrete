// Oppervlakte, inhoud en momenten van een tabel-B-rep met adaptieve randkwadratuur.
#include "boot15maat.h"
#include "wis.h"

namespace wkern::boot15 {
namespace {
// Vergelijk de momenten na schaling met een vaste lengtemaat, zodat
// een nulmoment ook een zinvol absoluut foutdoel heeft.
constexpr double L=32;
constexpr double schaal[]={1,L,L*L,L*L,L*L,L*L*L,L*L*L,L*L*L,L*L*L,L*L*L,L*L*L};
#ifdef WKERN_BOOT15_FIJN
constexpr int laag=7,hoog=13;
constexpr double doel=1e-10;
#else
constexpr int laag=5,hoog=9;
constexpr double doel=1e-9;
#endif

void voeg(Term& a,const Term& b,double w) {
    for (int i=0;i<11;++i) a[i]+=w*b[i];
}
bool schat(Som& fijn,const Term& grof,double tol) {
    bool goed=true;
    for (int i=0;i<11;++i) {
        double x=fijn.m[i],d=std::abs(x-grof[i]);
        fijn.fout[i]+=2*d+5e-14*std::abs(x);
        goed &= d<=tol*schaal[i]+1e-11*std::abs(x);
    }
    return goed;
}

Term flux(const Jet& j,P o) {
    const P n=kruis(j.du,j.dv);
    const auto [x,y,z]=j.p-o;
    const auto a=x*n.x,b=y*n.y,c=z*n.z;
    return {norm(n),(a+b+c)/3,
        x*a/2,y*b/2,z*c/2,x*x*a/3,y*y*b/3,z*z*c/3,
        x*y*a/2,y*z*b/2,z*x*c/2};
}

// Gauss-Legendre binnenin. Op de rand een Lobatto-regel inclusief de
// beide eindpunten. Differentieer daar de interpolant van u(t) zodat
// de afgeleide bij de werkelijk geprojecteerde baan hoort.
template<int N,bool rand> struct Regel {
    double x[N],w[N],d[N][N]{};
    Regel() {
        constexpr int graad=rand?N-1:N;
        double p[N]{};
        for (int i=0;i<N;++i) {
            double t=-wis::cos(pi*(rand?double(i)/(N-1):(i+.75)/(N+.5)));
            for (int j=0;;++j) {
                eis(j<24,"geen convergentie Legendre-regel");
                double a=1,b=t;
                for (int k=2;k<=graad;++k) {
                    double c=((2*k-1)*t*b-(k-1)*a)/k;
                    a=b; b=c;
                }
                double h=rand?(t*b-a)/((graad+1)*b):b*(1-t*t)/(graad*(a-t*b));
                if (std::abs(h)<5e-16) {
                    x[i]=t; p[i]=b;
                    w[i]=rand?2./(graad*(graad+1)*b*b):2*(1-t*t)/((graad*a)*(graad*a));
                    break;
                }
                t-=h;
            }
        }
        if (rand) for (int i=0;i<N;++i) for (int j=0;j<N;++j)
            if (i!=j) d[i][j]=p[i]/(p[j]*(x[i]-x[j]));
    }
};

template<int N> Term gauss(const Integraal& g,double u,double a,double b) {
    static const Regel<N,false> r;
    Term t{};
    double h=(b-a)/2;
    for (int j=0;j<N;++j)
        voeg(t,flux(g.s.eval({u,(a+b)/2+h*r.x[j]}),g.o),h*r.w[j]);
    return t;
}

Som strook(const Integraal& g,double u,double a,double b,int diepte=0) {
    Som t;
    t.m=gauss<hoog+1>(g,u,a,b);
    if (schat(t,gauss<laag>(g,u,a,b),doel*.2)) return t;
    eis(diepte<18,"binnenintegraal convergeert niet");
    double c=(a+b)*.5;
    t=strook(g,u,a,c,diepte+1);
    t.tel(strook(g,u,c,b,diepte+1));
    return t;
}

Som kolom(const Integraal& g,UV q) {
    Som t;
    if (q.v==g.basis) return t;
    const auto& s=g.s;
    const double a=g.basis,b=q.v;
    if (s.soort<=2 || s.soort==7) {
        // Rechte beschrijvende, vaste normaal, flux van graad hoogstens drie.
        Jet j=s.eval({q.u,(a+b)*.5});
        double h=(b-a)*.5;
        P d=j.dv*(h/std::sqrt(3.));
        voeg(t.m,flux({j.p-d,j.du,j.dv},g.o),h);
        voeg(t.m,flux({j.p+d,j.du,j.dv},g.o),h);
    } else if (s.soort==3) t.m=gauss<3>(g,q.u,a,b);
    else if (s.soort==6 && s.lap.kv.size()>std::size_t(2*s.lap.gv+2)) {
        double van=std::min(a,b),tot=std::max(a,b);
        const double teken=b<a?-1.:1.;
        for (int i=s.periode.v?int(std::floor(van)):0;i<=(s.periode.v?int(std::floor(tot)):0);++i)
            for (double k:s.lap.kv) if (k+i>van && k+i<tot) {
                t.tel(strook(g,q.u,van,k+i),teken);
                van=k+i;
            }
        t.tel(strook(g,q.u,van,tot),teken);
    } else t=strook(g,q.u,a,b);
    return t;
}

template<int N> Som boog(const Integraal& g,const Kromme* k,double t0,UV a,double t1,UV b,bool& splits) {
    static const Regel<N,true> r;
    UV q[N];
    q[0]=a; q[N-1]=b;
    for (int i=1;i<N-1;++i) {
        const double f=(1+r.x[i])*.5;
        const UV z=a+(b-a)*f;
        q[i]=k?g.s.zoek(k->punt(t0+(t1-t0)*f),z):z;
    }
    // Een grote geïsoleerde sprong kan wijzen op een overgang naar
    // een andere tak van een geplooide spline. Verfijn ook wanneer de
    // twee kwadraturen daar toevallig dezelfde waarde geven.
    if (k && g.s.soort==6) {
        double groot=0,som=0;
        for (int i=1;i<N;++i) {
            const UV stap=q[i]-q[i-1];
            double d=std::max(std::abs(stap.u),std::abs(stap.v));
            groot=std::max(d,groot);
            som+=d;
        }
        if (groot>.01 && groot>.6*som) splits=true;
    }
    Som t;
    for (int i=0;i<N;++i) {
        double du=0;
        for (int j=0;j<N;++j) du+=r.d[i][j]*(q[j].u-q[i].u);
        if (du!=0) t.tel(kolom(g,q[i]),-r.w[i]*du);
    }
    return t;
}
}

void Som::tel(const Som& t,double factor) {
    voeg(m,t.m,factor);
    voeg(fout,t.fout,std::abs(factor));
}
Som Integraal::langs(const Kromme* k,double t0,UV a,double t1,UV b,int diepte) const {
    bool splits=false;
    Som t=boog<hoog>(*this,k,t0,a,t1,b,splits);
    if (schat(t,boog<laag>(*this,k,t0,a,t1,b,splits).m,doel) && !splits) return t;
    eis(diepte<26,"randintegraal convergeert niet");
    const double mid=(t0+t1)*.5;
    UV c=(a+b)*.5;
    if (k) c=s.zoek(k->punt(mid),c);
    t=langs(k,t0,a,mid,c,diepte+1);
    t.tel(langs(k,mid,c,t1,b,diepte+1));
    return t;
}

void Som::voltooi(P o,Boot& boot) const {
    const double v=m[1],dv=fout[1];
    boot.bouw.m={v,m[0],dv,fout[0]};
    eis(v>0 && m[0]>0 && dv<=v*1e-7 && fout[0]<=m[0]*1e-7,"onzekere inhoud of oppervlakte");
    Drie c{},basis{o.x,o.y,o.z};
    for (int i=0;i<3;++i) {
        c[i]=m[2+i]/v;
        boot.centrum[i]=basis[i]+c[i];
        boot.dc[i]=(fout[2+i]+std::abs(c[i])*dv)/(v-dv);
    }
    // Verschuiving naar het zwaartepunt met absolute foutvoortplanting.
    double groot=0,grens=0;
    for (int i=0;i<3;++i) for (int k=0;k<=1;++k) {
        int j=(i+k)%3,h=5+3*k+i;
        double x=m[h]-v*c[i]*c[j];
        double d=fout[h]+dv*std::abs(c[i]*c[j])+(v+dv)*
            (boot.dc[i]*std::abs(c[j])+boot.dc[j]*std::abs(c[i])+boot.dc[i]*boot.dc[j]);
        if (k) {
            boot.tensor[i][j]=boot.tensor[j][i]=-x;
            boot.di[i][j]=boot.di[j][i]=d;
        } else for (int l=0;l<3;++l) if (l!=i) {
            boot.tensor[l][l]+=x;
            boot.di[l][l]+=d;
        }
    }
    double dz=0;
    for (int i=0;i<3;++i) {
        dz+=boot.dc[i]*boot.dc[i];
        eis(boot.tensor[i][i]>0,"niet-positieve traagheid");
        groot=std::max(groot,boot.tensor[i][i]);
        for (double d:boot.di[i]) grens=std::max(grens,d);
    }
    eis(dz<=1e-14*groot/v && grens<=1e-7*groot,"onzekere massamomenten");
}
}
