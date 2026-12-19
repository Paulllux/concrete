// Uitvoer van het lusmodel: gedeelde ribben, net en STEP.
#include "uitvoer9.h"
#include "randnet.h"
#include <map>
#include <numeric>
#include "wis.h"

namespace wkern::detail {void kaartnet(Net&,const std::vector<std::array<Id,2>>&);}
namespace wkern::bew {
namespace {
using V=Vec;
V operator+(V a,V b){for(int j=0;j<3;++j) a[j]+=b[j]; return a;}
V operator-(V a,V b){for(int j=0;j<3;++j) a[j]-=b[j]; return a;}
V operator*(V a,double k){for(auto& x:a) x*=k;return a;}
double in(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V uit(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double lengte(V a){return std::sqrt(in(a,a));}
V unit(V a){
    auto d=lengte(a);
    if(!(d>0)) throw NietOndersteund("nulrichting in uitvoer");
    return a*(1/d);
}
V dwars(V a,V n){return a-n*in(a,n);}
V vector(const P& p){
    V q;
    for(int j=0;j<3;++j){
        auto& i=p[j].i.c[0];
        q[j]=!p[j].q && i.l.teken()<=0 && i.h.teken()>=0 ? 0.:ben(p[j]);
        if(!std::isfinite(q[j])) throw NietOndersteund("coördinaat buiten uitvoerbereik");
    }
    return q;
}
// De twee stralen kiezen de korte boog. Bij een kwartellips zijn
// het de beide halve assen in de volgorde van de ribbe.
V monster(V a,V b,V c,const std::string& soort,double t){
    V x=a-c,y=b-c;
    if(soort=="spiraal"){
        double z=x[2]+t*(y[2]-x[2]);
        x[2]=y[2]=0;
        double h=t*wis::atan2(uit(x,y)[2],in(x,y));
        auto u=unit(x);
        V v{-u[1],u[0],0};
        return c+V{0,0,z}+(u*wis::cos(h)+v*wis::sin(h))*(lengte(x)+t*(lengte(y)-lengte(x)));
    }
    V n=unit(uit(x,y));
    if(soort=="verstek"){
        bool terug=x[2]!=0;
        if(terug){std::swap(x,y);t=1-t;}
        double h=t*wis::atan2(std::sqrt(2.)*std::abs(y[2])*lengte(x),in(x,y));
        return c+x*wis::cos(h)+V{0,0,std::copysign(lengte(x)/std::sqrt(2.),y[2])}*wis::sin(h);
    }
    if(soort=="ellips"){
        double h=t*1.5707963267948966;
        return c+x*wis::cos(h)+y*wis::sin(h);
    }
    double h=t*wis::atan2(lengte(uit(x,y)),in(x,y));
    return c+x*wis::cos(h)+uit(n,x)*wis::sin(h);
}
V normaal(const Vlak9& f,V p){
    auto v=p-f.c;
    auto& s=*f.stuk;
    if(s.type=="sphere") return unit(v);
    V u=unit(dwars(v,f.n));
    if(s.type=="torus") return unit(v-u*ben(s.r));
    if(s.type=="cone") return unit(u-f.n*wis::tan(ben(s.s)));
    return u;
}
}
Huid::Huid(const Model& m){
    std::map<V,Id> ids;
    std::map<std::tuple<Id,Id,std::string,V>,int> paren;
    std::vector<int> gebruik;
    auto knoop=[&](V p){
        auto [it,nieuw]=ids.emplace(p,Id(punten.size()));
        if(nieuw) punten.push_back(p);
        return it->second;
    };
    for(auto& s:m.stukken){
        Vlak9 f{&s,vector(s.c),vector(s.n),true,{}};
        bool vrij=s.type=="verloop" || s.type=="bilineair" || s.type=="spiraal" ||
                  s.type=="schroefvlak" || s.type=="rolrand";
        if(vrij) f.n={0,0,1};
        else if(s.type!="plane" && s.type!="sphere") f.n=unit(f.n);
        for(auto& l:s.lussen){
            if(l.size()<2) throw NietOndersteund("te korte lus bij bewerking");
            auto& rij=f.lussen.emplace_back();
            V som{},basis=vector(l.front().p);
            for(std::size_t j=0;j<l.size();++j){
                auto& r=l[j];
                V p=vector(r.p),q=vector(l[(j+1)%l.size()].p),c=vector(r.c);
                Id a=knoop(p),b=knoop(q);
                if(a==b) throw NietOndersteund("ribbe verdwijnt in uitvoer");
                auto sleutel=std::make_tuple(std::min(a,b),std::max(a,b),r.soort,c);
                auto [it,nieuw]=paren.emplace(sleutel,int(randen.size()+1));
                if(nieuw){randen.push_back({a,b,r.soort,c,r.baan}); gebruik.push_back(1);}
                int k=it->second;
                if(!nieuw && (randen[k-1].a!=b || ++gebruik[k-1]!=2))
                    throw NietOndersteund("dubbele of ongerichte ribbe bij bewerking");
                rij.push_back(nieuw?k:-k);
                V h=r.baan?r.baan(.5):r.soort.empty()?(p+q)*.5:monster(p,q,c,r.soort,.5);
                som=som+uit(p-basis,h-basis)+uit(h-basis,q-basis);
            }
            if(f.lussen.size()!=1) continue;
            if(s.type=="plane"){f.n=unit(som);f.c=basis;}
            else if(s.type!="rol" && !vrij && s.type!="dakbol" && s.type!="dakcilinder") {
                // In de hoeken van een rechthoekige parameterstrook
                // bepalen de raakrichtingen de zin, ook op een holle torus.
                double beste=0;
                for(std::size_t j=0;j<l.size();++j){
                    auto& r=l[j];
                    auto& vorig=l[(j+l.size()-1)%l.size()];
                    auto p=vector(r.p),a=vector(vorig.p),b=vector(l[(j+1)%l.size()].p);
                    if(s.type!="sphere" && lengte(dwars(p-f.c,f.n))<=ben(s.r)*1e-14) continue;
                    auto t=[&](const Rand& g,V q,V w,V eind){
                        V c=vector(g.c);
                        if(g.soort.empty()) return unit(w-q);
                        if(g.baan) return unit(w-q);
                        if(g.soort=="spiraal") return unit(w-q);
                        if(g.soort=="ellips") return unit(eind==q?w-c:c-q);
                        return unit(uit(uit(q-c,w-c),eind-c));
                    };
                    auto d=in(uit(t(vorig,a,p,p),t(r,p,b,p)),normaal(f,p));
                    if(std::abs(d)>std::abs(beste)) beste=d;
                }
                if(beste==0) throw NietOndersteund("onbepaalde vlakzin in uitvoer");
                f.positief=beste>0;
            }
        }
        vlakken.push_back(std::move(f));
    }
    if(vlakken.empty() || std::find(gebruik.begin(),gebruik.end(),1)!=gebruik.end())
        throw NietOndersteund("open grens bij bewerking");
}

Net Huid::net(bool fijn) const{
    Net net;
    auto& p=net.monsters;
    p=punten;
    auto voeg=[&](V v){ p.push_back(v); return Id(p.size()-1); };
    auto drie=[&](Id a,Id b,Id c){
        if(a!=b && b!=c && a!=c) net.driehoeken.push_back({a,b,c});
    };
    using Rij=std::vector<Id>;
    std::vector<Rij> rijen;
    const int n=fijn?96:16;
    for(auto& e:randen){
        Rij r={e.a};
        if(!e.soort.empty()) for(int i=1;i<n;++i)
            r.push_back(voeg(e.baan?e.baan(double(i)/n):monster(p[e.a],p[e.b],e.c,e.soort,double(i)/n)));
        r.push_back(e.b);
        rijen.push_back(std::move(r));
    }
    auto rij=[&](int k){
        auto r=rijen[std::abs(k)-1];
        if(k<0) std::reverse(r.begin(),r.end());
        return r;
    };
    auto strook=[&](const Rij& a,const Rij& b){
        if(a.size()!=b.size()) throw NietOndersteund("verschillende monsteraantallen");
        for(std::size_t i=1;i<a.size();++i){
            drie(a[i-1],a[i],b[i]);
            drie(a[i-1],b[i],b[i-1]);
        }
    };
    for(auto& f:vlakken){
        auto& s=*f.stuk;
        auto& l=f.lussen.front();
        bool dak=s.type=="dakcilinder" || s.type=="dakbol";
        if(s.type=="plane" || dak){
            int k=0;
            for(int j=1;j<3;++j) if(std::abs(f.n[j])>std::abs(f.n[k])) k=j;
            if(dak) k=2;
            Net kaart;
            kaart.monsters.resize(p.size());
            std::vector<std::array<Id,2>> kanten;
            for(auto& lus:f.lussen) for(auto e:lus){
                auto r=rij(e);
                for(auto j:r) kaart.monsters[j]={p[j][(k+1)%3],std::copysign(1.,f.n[k])*p[j][(k+2)%3],0};
                for(std::size_t j=1;j<r.size();++j) kanten.push_back({r[j-1],r[j]});
            }
            detail::kaartnet(kaart,kanten);
            if(dak){
                V a=p[rij(l[0]).front()],b=a;
                for(auto e:l) for(auto j:rij(e)) for(int i=0;i<2;++i){
                    a[i]=std::min(a[i],p[j][i]);
                    b[i]=std::max(b[i],p[j][i]);
                }
                std::vector<V> binnen;
                for(int i=0;i<30;++i) for(int j=0;j<30;++j)
                    binnen.push_back({a[0]+(b[0]-a[0])*(i+.47)/30,a[1]+(b[1]-a[1])*(j+.53)/30,0});
                vrij::verfijn_kaart(kaart,binnen);
                double r=ben(s.r);
                for(auto j=p.size();j<kaart.monsters.size();++j){
                    auto q=kaart.monsters[j];
                    double x=s.type=="dakbol"?q[0]-f.c[0]:0,y=q[1]-f.c[1];
                    q[2]=f.c[2]+std::sqrt(r*r-x*x-y*y);
                    voeg(q);
                }
            }
            for(auto t:kaart.driehoeken) net.driehoeken.push_back(t);
        } else if(s.type=="sphere"){
            Rij a;
            V som{};
            for(auto e:l){
                auto r=rij(e);
                a.insert(a.end(),r.begin(),r.end()-1);
                som=som+(p[r.front()]-f.c);
            }
            V pool=unit(som);
            Id top=voeg(f.c+pool*ben(s.r));
            a.push_back(a.front());
            auto vorig=a;
            for(int i=1;i<=n;++i){
                Rij b;
                for(std::size_t j=0;j+1<a.size();++j){
                    auto v=p[a[j]]-f.c;
                    b.push_back(i==n?top:voeg(f.c+unit(v*(n-i)+pool*(i*ben(s.r)))*ben(s.r)));
                }
                b.push_back(b.front());
                strook(vorig,b);
                vorig=std::move(b);
            }
        } else if(s.type=="bilineair"){
            // Een bilineair vlak heeft rechte randen. Voeg binnenin
            // een rooster toe en verbind dat met de vier randkoorden.
            V a=p[rij(l[0])[0]],b=p[rij(l[1])[0]],c=p[rij(l[2])[0]],d=p[rij(l[3])[0]];
            std::vector<Rij> r(n-1);
            for(int i=1;i<n;++i){
                double v=double(i)/n;
                for(int j=1;j<n;++j){
                    double u=double(j)/n;
                    r[i-1].push_back(voeg((a*(1-u)+b*u)*(1-v)+(d*(1-u)+c*u)*v));
                }
                if(i>1) strook(r[i-2],r[i-1]);
            }
            for(int k=0;k<4;++k){
                auto kant=rij(l[k]);
                Rij binnen;
                for(int j=0;j<n-1;++j)
                    binnen.push_back(k==0?r.front()[j]:k==1?r[j].back():k==2?r.back()[n-2-j]:r[n-2-j].front());
                drie(kant[0],kant[1],binnen[n/2-1]);
                for(int j=1;j<n-1;++j) drie(kant[j>=n/2],binnen[j],binnen[j-1]);
            }
        } else if(s.type=="rol" || s.type=="spiraal" || s.type=="rolrand"){
            // De rolbol raakt op elke beschrijvende zowel het
            // eindvlak als de cilinder. Bemonster de korte boog.
            auto a=rij(l[0]),b=rij(-l[2]),links=rij(-l[3]),rechts=rij(l[1]);
            auto vorig=a;
            for(int i=1;i<=n;++i){
                Rij r;
                if(i==n) r=b;
                else {
                    r.push_back(links[i]);
                    for(int j=1;j<n;++j){
                        V c=p[b[j]]-f.n*ben(s.s);
                        if(s.middelpunten) c=s.middelpunten(double(j)/n);
                        if(s.type=="spiraal") c[2]=p[a[j]][2];
                        r.push_back(voeg(monster(p[a[j]],p[b[j]],c,"boog",double(i)/n)));
                    }
                    r.push_back(rechts[i]);
                }
                strook(vorig,r);
                vorig=std::move(r);
            }
        } else if(s.type=="torus"){
            if(l.size()!=3 && l.size()!=4) throw NietOndersteund("ongeldige torusstrook");
            auto it=std::find_if(l.begin(),l.end(),[&](int k){
                V c=randen[std::abs(k)-1].c;
                return lengte(dwars(c-f.c,f.n))<ben(s.r)*.5;
            });
            if(it==l.end()) throw NietOndersteund("parallel van torus ontbreekt");
            auto k=std::size_t(it-l.begin());
            auto a=rij(*it),links=rij(-l[(k+l.size()-1)%l.size()]),rechts=rij(l[(k+1)%l.size()]);
            auto vorig=a;
            for(int i=1;i<=n;++i){
                Rij b;
                if(i==n) b=l.size()==4?rij(-l[(k+2)%4]):Rij(n+1,links[i]);
                else {
                    auto v=p[links[i]]-f.c;
                    auto c=f.c+f.n*in(v,f.n);
                    double d=lengte(dwars(v,f.n));
                    b.push_back(links[i]);
                    for(int j=1;j<n;++j) b.push_back(voeg(c+unit(dwars(p[a[j]]-f.c,f.n))*d));
                    b.push_back(rechts[i]);
                }
                strook(vorig,b);
                vorig=std::move(b);
            }
        } else {
            auto it=std::find_if(l.begin(),l.end(),[&](int k){return !randen[std::abs(k)-1].soort.empty();});
            if(it==l.end() || (l.size()!=4 && l.size()!=3)) throw NietOndersteund("ongeldige mantelstrook");
            auto k=std::size_t(it-l.begin());
            auto a=rij(*it);
            strook(a,l.size()==4?rij(-l[(k+2)%4]):Rij(a.size(),rij(l[(k+1)%3]).back()));
        }
    }
    for(auto& v:p) v=v*1000.;
    return net;
}
}
