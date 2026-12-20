#include "instructie.h"
#include "nurbs.h"
#include "wis.h"
#include <emmintrin.h>

namespace wkern::vrij11 {
namespace {

void richting(int g,const Rij& k,std::size_t n) {
    eis(g>=1 && g<=15 && n>std::size_t(g) && n<=1024 && k.size()==n+g+1,
        "ongeldige graad of aantal knopen");
    eis(k[g]==0 && k[n]==1 && std::is_sorted(k.begin(),k.end()),"ongeldig knoopinterval");
    for (std::size_t i=0;i<k.size();++i) {
        eis(k[i]>=0 && k[i]<=1,"geen ingeklemde knopen");
        if (i && k[i]>k[i-1]) eis(k[i]-k[i-1]>=1e-6,"te kleine knoopafstand");
        if (i && i<n) eis(k[i]<k[i+g],"te hoge knoopmultipliciteit");
    }
}

// Lokale Cox-de Boor-basis. De laatste elevatiestap geeft tevens
// de afgeleiden via de verschillen van twee bases van graad g-1.
// Het vak: de eerste knoop in [0, n) groter dan t (zoals std::upper_bound), min één. Eerst het vak van
// de vorige evaluatie met dezelfde knopen (Newton en kwadratuur blijven meestal in hetzelfde vak), dan
// zonder sprongen halveren; beide geven precies hetzelfde vak.
struct Vorig { const double* k=nullptr; std::size_t n=0; int s=-1; };
thread_local Vorig vorig_vak[2]; // per richting (u, v) van de lap
int vak_van(const Rij& k,std::size_t n,double t,int richting) {
    Vorig& vorig=vorig_vak[richting];
    const double* a=k.data();
    if (vorig.k==a && vorig.n==n) {
        const int s=vorig.s;
        if (s>=0 && a[s]<=t && (std::size_t(s)+1==n || a[s+1]>t)) return s;
    }
    std::size_t lo=0,m=n;
    while (m>1) {
        const std::size_t half=m/2;
        lo=a[lo+half]<=t?lo+half:lo;
        m-=half;
    }
    const int s=int(lo+(a[lo]<=t))-1;
    vorig.k=a; vorig.n=n; vorig.s=s;
    return s;
}
struct Basis {
    int eerste;
    double b[16],d[16];   // alleen b[0..g] en d[0..g] worden gelezen (en hieronder gezet)
    Basis(double t,int g,const Rij& k,int richting=0) {
        b[0]=1; d[0]=0;
        eis(t>=-1e-14 && t<=1+1e-14,"buiten het parametergebied");
        t=std::clamp(t,0.,1.);
        const int s=vak_van(k,k.size()-std::size_t(g)-1,t,richting);
        eerste=s-g;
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
        // De laatste stap geeft ook de afgeleiden.
        double over=0,vorig=0;
        for (int j=0;j<g;++j) {
            const double a=k[s+j+1-g],z=k[s+j+1];
            const double q=b[j]/(z-a);
            b[j]=over+(z-t)*q;
            over=(t-a)*q;
            d[j]=g*(vorig-q);
            vorig=q;
        }
        b[g]=over;
        d[g]=g*vorig;
    }
};

template<int N> struct Gauss {
    double x[N],w[N];
    Gauss() {
        for (int i=0;i<N/2;++i) {
            double t=wis::cos(pi*(i+0.75)/(N+0.5));
            for (int j=0;;++j) {
                eis(j<16,"Gauss-Legendre convergeert niet");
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
    M som(double a,double b,const std::function<M(double)>& f) const {
        const double h=(b-a)*0.5;
        M s;
        double rv=0,ra=0;
        auto tel=[](double& som,double& rest,double t) {
            double y=t-rest;
            double r=som+y;
            rest=(r-som)-y;
            som=r;
        };
        for (int i=0;i<N;++i) {
            const M t=f(a+h*(1+x[i]))*w[i];
            tel(s.v,rv,t.v);
            tel(s.a,ra,t.a);
            // Bij geneste integratie wegen de absolute fouten van de
            // binnenintegraal mee, ook wanneer bijdragen elkaar opheffen.
            s.dv+=t.dv+2e-14*instr::abs(t.v);
            s.da+=t.da+2e-14*instr::abs(t.a);
        }
        eis(std::isfinite(s.a) && std::isfinite(s.v),"ongeldige integrand");
        return s*h;
    }
};

template<int N,int H=2*N>
M splits(double a,double b,const std::function<M(double)>& f,int diepte,double absdoel) {
    static const Gauss<N> laag;
    static const Gauss<H> hoog;
    const M l=laag.som(a,b,f);
    M h=hoog.som(a,b,f);
    auto goed=[&](double x,double y) { return instr::abs(x-y)<=absdoel+2e-13*instr::abs(y); };
    if (goed(l.a,h.a) && goed(l.v,h.v)) {
        h.dv+=2*instr::abs(h.v-l.v);
        h.da+=2*instr::abs(h.a-l.a);
        return h;
    }
    eis(diepte<18,"foutdoel Gauss-Legendre niet bereikt");
    const double m=(a+b)*0.5;
    return splits<N,H>(a,m,f,diepte+1,absdoel/2)+splits<N,H>(m,b,f,diepte+1,absdoel/2);
}

}

M integraal(double a,double b,const std::function<M(double)>& f) {
    return a==b ? M{} : splits<orde>(a,b,f,0,2e-14);
}

M hoge_integraal(const std::function<M(double)>& f) {
    // Gladde lappen van hoge graad. Meer punten per vak besparen veel
    // verworpen oudervakken, met dezelfde fouttoets en halvering.
    return splits<5*orde,7*orde>(0,1,f,0,2e-14);
}

void Lap::toets() const {
    richting(gu,ku,p.size());
    richting(gv,kv,p.front().size());
    eis(w.size()==p.size(),"gewichten ontbreken");
    for (std::size_t i=0;i<p.size();++i) {
        eis(p[i].size()==p.front().size() && w[i].size()==p[i].size(),"onregelmatig stuurpuntennet");
        for (std::size_t j=0;j<p[i].size();++j)
            eis(w[i][j]>=1e-4 && w[i][j]<=1e4 && norm(p[i][j])<=1e4,"ongeldig stuurpunt of gewicht");
    }
}

// Dezelfde bewerkingen in dezelfde volgorde als
//     t = k b[j], tv = k d[j];  z += t;  zv += tv;  r = r + q t;  rv = rv + q tv
//     h += z a.b[i];  hu += z a.d[i];  hv += zv a.b[i];  s = s + r a.b[i];  su = su + r a.d[i];  sv = sv + rv a.b[i]
//     s = s / h;  su = (su - s hu) / h;  sv = (sv - s hv) / h
// maar twee getallen per SSE2-instructie: (x, y) en (z, gewicht), met 1 als vierde coördinaat van de pool
// (1 t = t exact). IEEE 754 rondt elke baan apart af: bit voor bit dezelfde uitkomst.
Jet Lap::operator()(double u,double v) const {
    Basis a(u,gu,ku,0),b(v,gv,kv,1);
    const __m128d een=_mm_set_sd(1.0);
    __m128d s_xy=_mm_setzero_pd(),s_zh=_mm_setzero_pd();
    __m128d su_xy=_mm_setzero_pd(),su_zh=_mm_setzero_pd();
    __m128d sv_xy=_mm_setzero_pd(),sv_zh=_mm_setzero_pd();
    for (int i=0;i<=gu;++i) {
        const P* rij=p[std::size_t(a.eerste+i)].data()+b.eerste;
        const double* wrij=w[std::size_t(a.eerste+i)].data()+b.eerste;
        __m128d r_xy=_mm_setzero_pd(),r_zw=_mm_setzero_pd(),rv_xy=_mm_setzero_pd(),rv_zw=_mm_setzero_pd();
        for (int j=0;j<=gv;++j) {
            const __m128d q_xy=_mm_loadu_pd(&rij[j].x);
            const __m128d q_z1=_mm_unpacklo_pd(_mm_load_sd(&rij[j].z),_mm_shuffle_pd(een,een,0));
            const __m128d k=_mm_set1_pd(wrij[j]);
            const __m128d ttv=_mm_mul_pd(k,_mm_set_pd(b.d[j],b.b[j]));   // (k b[j], k d[j])
            const __m128d t=_mm_unpacklo_pd(ttv,ttv),tv=_mm_unpackhi_pd(ttv,ttv);
            r_xy=_mm_add_pd(r_xy,_mm_mul_pd(q_xy,t));
            r_zw=_mm_add_pd(r_zw,_mm_mul_pd(q_z1,t));
            rv_xy=_mm_add_pd(rv_xy,_mm_mul_pd(q_xy,tv));
            rv_zw=_mm_add_pd(rv_zw,_mm_mul_pd(q_z1,tv));
        }
        const __m128d ab=_mm_set1_pd(a.b[i]),ad=_mm_set1_pd(a.d[i]);
        s_xy=_mm_add_pd(s_xy,_mm_mul_pd(r_xy,ab));   s_zh=_mm_add_pd(s_zh,_mm_mul_pd(r_zw,ab));
        su_xy=_mm_add_pd(su_xy,_mm_mul_pd(r_xy,ad)); su_zh=_mm_add_pd(su_zh,_mm_mul_pd(r_zw,ad));
        sv_xy=_mm_add_pd(sv_xy,_mm_mul_pd(rv_xy,ab)); sv_zh=_mm_add_pd(sv_zh,_mm_mul_pd(rv_zw,ab));
    }
    const __m128d h=_mm_unpackhi_pd(s_zh,s_zh),hu=_mm_unpackhi_pd(su_zh,su_zh),hv=_mm_unpackhi_pd(sv_zh,sv_zh);
    s_xy=_mm_div_pd(s_xy,h); s_zh=_mm_div_pd(s_zh,h);
    su_xy=_mm_div_pd(_mm_sub_pd(su_xy,_mm_mul_pd(s_xy,hu)),h);
    su_zh=_mm_div_pd(_mm_sub_pd(su_zh,_mm_mul_pd(s_zh,hu)),h);
    sv_xy=_mm_div_pd(_mm_sub_pd(sv_xy,_mm_mul_pd(s_xy,hv)),h);
    sv_zh=_mm_div_pd(_mm_sub_pd(sv_zh,_mm_mul_pd(s_zh,hv)),h);
    Jet j;
    _mm_storeu_pd(&j.p.x,s_xy);   _mm_store_sd(&j.p.z,s_zh);
    _mm_storeu_pd(&j.du.x,su_xy); _mm_store_sd(&j.du.z,su_zh);
    _mm_storeu_pd(&j.dv.x,sv_xy); _mm_store_sd(&j.dv.z,sv_zh);
    return j;
}

Lap deel(const Lap& l,double umin,double vmin) {
    eis(l.p.size()==std::size_t(l.gu+1) && l.p.front().size()==std::size_t(l.gv+1) &&
        umin>=0 && umin<1 && vmin>=0 && vmin<1,"geen rechthoekige Bezier-trim");
    Lap r=l;
    // De rechter diagonaal van de Casteljau, in homogene coördinaten.
    auto meng=[&](int i,int j,int k,int h,double t) {
        const double a=(1-t)*r.w[i][j],b=t*r.w[k][h];
        r.p[i][j]=(r.p[i][j]*a+r.p[k][h]*b)/(a+b);
        r.w[i][j]=a+b;
    };
    if (umin>0) for (int n=r.gu;n;--n)
        for (int i=0;i<n;++i) for (int j=0;j<=r.gv;++j) meng(i,j,i+1,j,umin);
    if (vmin>0) for (int n=r.gv;n;--n)
        for (int i=0;i<=r.gu;++i) for (int j=0;j<n;++j) meng(i,j,i,j+1,vmin);
    return r;
}

Id Bouw::punt(P p) {
    eis(norm(p)<=1e5,"ongeldig netpunt");
    // Kies dezelfde index aan beide kanten van de naad, ook op een celgrens.
    auto cel=[](double t){return std::llround(t*1e6);};
    constexpr double eps=1e-10;
    for (auto x=cel(p.x-eps);x<=cel(p.x+eps);++x)
        for (auto y=cel(p.y-eps);y<=cel(p.y+eps);++y)
            for (auto z=cel(p.z-eps);z<=cel(p.z+eps);++z) {
                auto i=ids.find({x,y,z});
                if (i==ids.end()) continue;
                auto q=net.monsters[i->second];
                if (norm(P{q[0],q[1],q[2]}/1000-p)<=eps) return i->second;
            }
    const Id n=Id(net.monsters.size());
    eis(ids.emplace(std::array<long long,3>{cel(p.x),cel(p.y),cel(p.z)},n).second,
        "onvoldoende gescheiden netpunten");
    net.monsters.push_back({p.x*1000,p.y*1000,p.z*1000});
    return n;
}
void Bouw::driehoek(Id a,Id b,Id c) {
    if (a!=b && b!=c && a!=c) net.driehoeken.push_back({a,b,c});
}
void Bouw::vierhoek(Id a,Id b,Id c,Id d) {
    driehoek(a,b,c);
    driehoek(a,c,d);
}
void Bouw::rooster(int nu,int nv,const std::function<P(double,double)>& f,bool keer) {
    std::vector<Id> vorige(nv+1),rij(nv+1);
    for (int i=0;i<=nu;++i) {
        for (int j=0;j<=nv;++j) {
            rij[j]=punt(f(double(i)/nu,double(j)/nv));
            if (i && j) {
                if (keer) vierhoek(vorige[j-1],vorige[j],rij[j],rij[j-1]);
                else vierhoek(vorige[j-1],rij[j-1],rij[j],vorige[j]);
            }
        }
        rij.swap(vorige);
    }
}
}

namespace wkern::nurbs {
double Kromme::gewicht(double t) const {
    vrij11::Basis a(t,g,k);
    double h=0;
    for (int i=0;i<=g;++i) h+=a.b[i]*w[a.eerste+i];
    return h;
}
// Ten opzichte van de eerste pool van het vak: een coördinaat die alle polen van het vak delen, komt er exact uit
// (een rand in het vlak y = 730 blijft op 730; het gewogen gemiddelde van de polen zelf rondt af).
std::pair<P,P> Kromme::raak(double t) const {
    vrij11::Basis a(t,g,k);
    const P o=p[a.eerste];
    P s,d;
    double h=0,dh=0;
    for (int i=0;i<=g;++i) {
        int j=a.eerste+i;
        double b=w[j]*a.b[i],v=w[j]*a.d[i];
        const P q=p[j]-o;
        s=s+q*b; d=d+q*v;
        h+=b; dh+=v;
    }
    return {o+s/h,(d-s*(dh/h))/h};
}
P Kromme::operator()(double t) const { return raak(t).first; }
}
