#include "instructie.h"
#include "nurbs.h"
#include "wis.h"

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
struct Basis {
    int eerste;
    double b[16],d[16];   // alleen b[0..g] en d[0..g] worden gelezen (en hieronder gezet)
    Basis(double t,int g,const Rij& k) {
        b[0]=1; d[0]=0;
        eis(t>=-1e-14 && t<=1+1e-14,"buiten het parametergebied");
        t=std::clamp(t,0.,1.);
        const int s=int(std::upper_bound(k.begin(),k.end()-g-1,t)-k.begin())-1;
        eerste=s-g;
        for (int h=1;h<=g;++h) {
            double over=0,vorig=0;
            for (int j=0;j<h;++j) {
                const double a=k[s+j+1-h],z=k[s+j+1];
                const double q=b[j]/(z-a);
                b[j]=over+(z-t)*q;
                over=(t-a)*q;
                if (h==g) d[j]=g*(vorig-q);
                vorig=q;
            }
            b[h]=over;
            if (h==g) d[h]=g*vorig;
        }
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

Jet Lap::operator()(double u,double v) const {
    Basis a(u,gu,ku),b(v,gv,kv);
    P s,su,sv;
    double h=0,hu=0,hv=0;
    for (int i=0;i<=gu;++i) {
        P r,rv;
        double z=0,zv=0;
        for (int j=0;j<=gv;++j) {
            const P q=p[a.eerste+i][b.eerste+j];
            const double k=w[a.eerste+i][b.eerste+j];
            const double t=k*b.b[j],tv=k*b.d[j];
            z+=t; zv+=tv;
            r=r+q*t; rv=rv+q*tv;
        }
        h+=z*a.b[i]; hu+=z*a.d[i]; hv+=zv*a.b[i];
        s=s+r*a.b[i]; su=su+r*a.d[i]; sv=sv+rv*a.b[i];
    }
    s=s/h;
    return {s,(su-s*hu)/h,(sv-s*hv)/h};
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
std::pair<P,P> Kromme::raak(double t) const {
    vrij11::Basis a(t,g,k);
    P s,d;
    double h=0,dh=0;
    for (int i=0;i<=g;++i) {
        int j=a.eerste+i;
        double b=w[j]*a.b[i],v=w[j]*a.d[i];
        s=s+p[j]*b; d=d+p[j]*v;
        h+=b; dh+=v;
    }
    return {s/h,(d-s*(dh/h))/h};
}
P Kromme::operator()(double t) const { return raak(t).first; }
}
