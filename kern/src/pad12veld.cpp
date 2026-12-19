// Nulvlak van een afstandsveld op een assenrooster: tekens per cel, snijpunten en net.
#include "instructie.h"
#include "pad12veld.h"

namespace wkern::pad12 {

Rij asrij(double a,double b,double stap) {
    eis(stap>0 && a<b && (b-a)/stap<2000,"rooster buiten bereik");
    int n=int(std::ceil((b-a)/stap));
    Rij r;
    for (int i=0;i<=n;++i) r.push_back(a+(b-a)*i/n);
    return r;
}

namespace {
// Nummer van het eerste hoekpunt plus de richting van de ribbe.
int rib(int u,int v) {
    int a=u&v;
    return (u^v)==1 ? ((a>>1)&3) : (u^v)==2 ? 4+(a&1)+((a&4)>>1) : 8+a;
}
constexpr int zij[6][4]={{0,2,3,1},{4,5,7,6},{0,1,5,4},{2,6,7,3},{0,4,6,2},{1,3,7,5}};
}

void Veld::net(Bouw& b) const {
    // Eén index per roosterzijde, gedeeld door de vier buurcellen.
    const size_t nx=x.size(),ny=y.size(),nz=z.size();
    eis(f.size()==nx*ny*nz,"onvolledig afstandsveld");
    using Rand=std::array<Id,3>;
    std::vector<Rand> laag(2*nx*ny,{geen,geen,geen});
    auto nieuw=[&](P p) {
        auto& m=b.net.monsters;
        m.push_back({1000*p.x,1000*p.y,1000*p.z});
        return Id(m.size()-1);
    };
    auto punt=[&](Id i) {
        auto p=b.net.monsters[i];
        return P{p[0],p[1],p[2]}/1000;
    };
    // Vier tekens op een yz-zijvlak. Twee opeenvolgende zijvlakken
    // leveren het celmasker. Lees de acht afstanden pas bij een snede.
    std::vector<unsigned char> teken(nx);
    for (size_t k=0;k+1<nz;++k) {
        auto begin=laag.begin()+((k+1)%2)*nx*ny;
        std::fill_n(begin,nx*ny,Rand{geen,geen,geen});
        auto cel=[&](size_t i,size_t j) {
            double g[8];
            for (int a=0;a<8;++a)
                g[a]=f[index(i+(a&1),j+((a>>1)&1),k+(a>>2))];
            Id snij[12];
            int volg[12];
            std::fill_n(volg,12,-1);
            auto rand=[&](int a,int c) {
                const int u=a&c,as=(a^c)>>1,e=rib(a,c);
                const size_t l=i+(u&1),m=j+((u>>1)&1),n=k+(u>>2);
                Id& id=laag[index(l,m,n%2)][as];
                if (id==geen) {
                    const double t=std::clamp(g[u]/(g[u]-g[a|c]),0.001,0.999);
                    P p{x[l],y[m],z[n]};
                    if (as==0) p.x+=(x[l+1]-x[l])*t;
                    if (as==1) p.y+=(y[m+1]-y[m])*t;
                    if (as==2) p.z+=(z[n+1]-z[n])*t;
                    id=nieuw(p);
                }
                snij[e]=id;
                return e;
            };
            bool zadel=false;
            for (int h=0;h<6;++h) {
                const auto& v=zij[h];
                int aantal=0;
                for (int l=0;l<4;++l) {
                    int a=v[l],c=v[(l+1)%4];
                    if (g[a]<0 || g[c]>=0) continue;
                    // De negatieve hoekpunten tussen in- en uittrede
                    // vormen één keten. Ook bij vier snijpunten kiezen
                    // beide aangrenzende cellen dus dezelfde verbinding.
                    int start=rand(a,c),w=l+1;
                    while (g[v[(w+1)%4]]<0) ++w;
                    int eind=rand(v[w%4],v[(w+1)%4]);
                    volg[start]=eind;
                    if (++aantal==2) zadel=true;
                }
            }
            for (int a=0;a<12;++a) if (volg[a]>=0) {
                int e=a,n=0;
                Id lus[12];
                do {
                    eis(n<12 && volg[e]>=0,"open celrand");
                    lus[n++]=snij[e];
                    int volgende=volg[e]; volg[e]=-1; e=volgende;
                } while (e!=a);
                if (n==3) b.driehoek(lus[0],lus[1],lus[2]);
                else if (n==4 && !zadel) b.vierhoek(lus[0],lus[1],lus[2],lus[3]);
                else {
                    P m;
                    for (int u=0;u<n;++u) m=m+punt(lus[u]);
                    Id midden=nieuw(m/n);
                    for (int u=0;u<n;++u) b.driehoek(midden,lus[u],lus[(u+1)%n]);
                }
            }
        };
        for (size_t j=0;j+1<ny;++j) {
            const double* onder=f.data()+index(0,j,k);
            const double* bovenste=onder+nx*ny;
            for (size_t i=0;i<nx;++i)
                teken[i]=(onder[i]<0)+4*(onder[i+nx]<0)+
                         16*(bovenste[i]<0)+64*(bovenste[i+nx]<0);
            for (size_t i=0;i+1<nx;++i) {
                const int masker=teken[i]+2*teken[i+1];
                if (masker && masker!=255) cel(i,j);
            }
        }
    }
}
}
