// Overgangen in het lusmodel: verlopende profielen, afschuin- en boogoppervlakken en halve cilinders.
#include "model9.h"
#include "randintegraal.h"

namespace wkern::bew {
namespace {
namespace ri=vrij::rand;
using ri::S;
S schijf(const R& x){
    const auto& b=x.i.c.front();
    return ri::van({b.l,b.h,Z(1).schuif(x.i.bits)});
}
R interval(S s){return R(R(0).i.constante(ri::bereik(s)));}

// De vier hoekpunten bepalen een bilineair vlakstuk. De twee
// afstanden staan loodrecht op elkaar. Voor de fout gebruiken we
// tweemaal de Gaussgrens van randintegraal.h (beide normen 2).
R afschuinopp(R h,R a,R b,R c,R d){
    S x=schijf(a),y=schijf(b),dx=schijf(c-a),dy=schijf(d-b),z=schijf(h);
    auto f=[&](S u,S v){
        S p=x+dx*u,q=y+dy*u,k=q*dx*(1-v)+p*dy*v;
        return ri::wortel((p*p+q*q)*z*z+k*k);
    };
    auto vak=[&](auto& zelf,S u,S v,double t,int n)->S{
        try {
            double m=f(u.ruim(2*t),v.ruim(2*t)).norm();
            S som;
            for(auto& p:ri::regel) for(auto& q:ri::regel){
                S i=p[0]*t,j=q[0]*t;
                som=som+(f(u-i,v-j)+f(u-i,v+j)+f(u+i,v-j)+f(u+i,v+j))*(p[1]*q[1]);
            }
            return som.ruim(m*0x1p-80)*(t*t);
        } catch(const ri::Splits&){
            if(n>=8) throw NietOndersteund("onbesliste oppervlakte van afschuinverloop");
            S s;
            for(int i:{-1,1}) for(int j:{-1,1}) s=s+zelf(zelf,u+i*t/2,v+j*t/2,t/2,n+1);
            return s;
        }
    };
    return interval(vak(vak,.5,.5,.5,0));
}
}
R boogopp(R r,R s,R lengte,R beta){
    // De middelpunten verschuiven r/cos(beta) langs de bissectrice.
    // Met t=tan(theta/2) is de Jacobiaan rationaal op één wortel na.
    auto k=schijf((s-r)/lengte),c=schijf(cos(beta)),t=schijf(tan(beta/2));
    auto f=[&](S u){
        S v=t*u,w=v*v;
        S helling=k*(1-(1-w)/((1+w)*c));
        return ri::wortel(1+helling*helling)*t*2/(1+w);
    };
    return (r+s)*lengte*interval(ri::integraal(f,false));
}
void Model::verloop(Lus l){stukken.push_back({"verloop",{},{},0,0,{std::move(l)},deel});}

namespace {
struct Snede {
    R a,b,r;
    P begin,eind,midden;
};
}
// Een halve staande cilinder, deellijn in het yz-vlak. Het raakpunt
// op de cilinder volgt een schroeflijn, dat op de kap een spiraal.
void halve_huid(Model& m,P basis,R r,R h,R d1,R d2,bool rond){
    P z=as(2),c=basis+h*z;
    constexpr int n=8;
    std::array<P,n+1> voet,wand,top,hart;
    for(int i=0;i<=n;++i){
        R a=(i-n/2)*pi()/n;
        P u=i==0?-as(1):i==n?as(1):i==n/2?as(0):P{cos(a),sin(a),0};
        R d=d1+(d2-d1)*i/n;
        voet[i]=basis+u*r;
        wand[i]=c+u*r-z*d;
        top[i]=c+u*(r-d);
        hart[i]=top[i]-z*d;
    }
    auto krom=[&](P p){
        Rand v(p);
        v.soort="spiraal"; v.c=c;
        return v;
    };
    auto bocht=[&](P p,int j){return rond?boog(p,hart[j]):Rand(p);};
    Lus boven,onder;
    for(int i=0;i<n;++i){
        int j=i+1;
        onder.push_back(boog(voet[i],basis));
        boven.push_back(krom(top[i]));
        m.cilinder({boog(voet[i],basis),voet[j],krom(wand[j]),wand[i]},basis,z,r);
        Lus l{krom(wand[i]),bocht(wand[j],j),krom(top[j]),bocht(top[i],i)};
        m.stukken.push_back({rond?"spiraal":"schroefvlak",c,z,r,0,{std::move(l)},m.deel});
    }
    onder.push_back(voet[n]); boven.push_back(top[n]);
    m.vlak(keer(onder));
    m.vlak(boven);
    m.vlak({voet[0],bocht(wand[0],0),top[0],bocht(top[n],n),wand[n],voet[n]});
}

bool verloop9(const Ops& ops,Model& m){
    if(ops.size()!=2 || ops[0].draai) return false;
    auto& basis=ops[0];
    auto& o=ops[1];
    if(o.verloop.empty() && !o.met_hoek) return false;
    if(o.randen.size()!=1) return false;
    auto p=o.randen[0][0],q=o.randen[0][1];
    int k=-1;
    for(int j=0;j<3;++j) if(p[j]!=q[j]){
        if(k!=-1) return false;
        k=j;
    }
    if(k<0) return false;
    if(p[k]>q[k]) std::swap(p,q);
    auto e=as(k);
    std::vector<P> v;
    R h=q[k]-p[k];
    if(basis.vorm=="box"){
        if(basis.hoek[k]!=p[k] || basis.maten[k]!=h) return false;
        v.push_back(basis.hoek);
        int x=(k+1)%3,y=(k+2)%3;
        for(int j:{x,y,x}) v.push_back(v.back()+as(j)*(j==x && v.size()==3?-basis.maten[j]:basis.maten[j]));
    } else if(basis.vorm.compare(0,6,"prism_")==0 && basis.as==k){
        if(basis.hoek[k]!=p[k] || basis.lengte!=h) return false;
        for(auto& punt:basis.profiel){
            P a=basis.hoek;
            int n=0;
            for(int j=0;j<3;++j) if(j!=k) a[j]=punt[n++];
            v.push_back(a);
        }
    } else return false;
    auto it=std::find(v.begin(),v.end(),p);
    if(it==v.end()) return false;
    std::rotate(v.begin(),it,v.end());
    R grond,omtrek;
    for(std::size_t j=0;j<v.size();++j){
        auto a=v[j],b=v[(j+1)%v.size()];
        grond=grond+dot(kruis(a,b),e)/2;
        omtrek=omtrek+norm(a-b);
    }
    if(grond<0){grond=-grond;std::reverse(v.begin()+1,v.end());}
    eis(grond>0,"leeg grondvlak");
    // Bewijs dat het grondprofiel eenvoudig is en dat de ingreep
    // binnen een lege schijf rond de gekozen hoek blijft.
    auto links=[&](P a,P b,P c){return teken(dot(kruis(b-a,c-a),e));};
    auto n=v.size();
    for(std::size_t i=0;i<n;++i){
        auto a=v[i],b=v[(i+1)%n];
        eis(links(a,b,v[(i+2)%n])!=0,"ontaarde profielhoek");
        for(std::size_t j=i+2;j<n;++j){
            if(i==0 && j+1==n) continue;
            auto c=v[j],d=v[(j+1)%n];
            eis(links(a,b,c)*links(a,b,d)>0 || links(c,d,a)*links(c,d,b)>0,"kruisend prismaprofiel");
        }
    }
    const auto u=een(v.back()-p),w=een(v[1]-p);
    const int zin=links(v.back(),p,v[1]);
    const bool rond=o.soort=="afrond";
    auto coshoek=dot(u,w),sinhoek=norm(kruis(u,w));
    if(o.met_hoek && coshoek!=0) return false;
    R tangent=(1+coshoek)/sinhoek,hoek=atan(tangent);
    int ref=0;
    for(auto& a:o.punten){
        eis(p[k]<a[k] && a[k]<q[k],"referentie buiten prisma");
        for(int j:{1,-1}){
            auto b=j>0?v.back():v[1];
            R t=dot(a-p,b-p);
            if(!links(p,b,a) && t>0 && t<dot(b-p,b-p)){
                eis(!ref || ref==j,"dubbel referentievlak");
                ref=j;
            }
        }
    }
    eis(o.punten.empty() || ref,"referentievlak niet gevonden");
    auto rij=o.verloop;
    if(o.met_hoek){
        eis(o.hoekgraden<90,"ongeldige afschuinhoek op haakse ribbe");
        R d=o.d*(o.hoekgraden==45?R(1):tan(pi()*o.hoekgraden/180));
        rij={{p,o.d,d},{q,o.d,d}};
    }
    std::stable_sort(rij.begin(),rij.end(),[&](const Knoop& a,const Knoop& b){return a.p[k]<b.p[k];});
    eis(rij.front().p==p && rij.back().p==q,"verloop mist een uiteinde");
    std::vector<Snede> sneden;
    R grens=0;
    for(auto& t:rij){
        eis(t.p-p==e*(t.p[k]-p[k]),"verlooppunt naast ribbe");
        R r=rond?t.d1:R(0),a=rond?r*tangent:ref<0?t.d2:t.d1,b=rond?a:ref<0?t.d1:t.d2;
        eis(rond || (a>0 && b>0 && coshoek==0),"afschuinverloop buiten haaks profiel");
        if(!o.met_hoek || sneden.empty()) grens=std::max(grens,rond?r:std::max(a,b));
        sneden.push_back({a,b,r,t.p+u*a,t.p+w*b,t.p+(u+w)*(r/sinhoek)});
    }
    if(rond) grens=grens*tangent;
    for(std::size_t j=1;j+1<n;++j){
        P a=v[j],b=v[j+1],d=b-a;
        R t=std::max(R(0),std::min(R(1),dot(p-a,d)/dot(d,d)));
        eis(norm(a+d*t-p)>grens,"verloop bereikt andere ribbe");
    }
    auto delta=[&](const Snede& a)->R{return rond?a.r*a.r*(tangent-hoek):a.a*a.b/2;};
    auto kap=[&](const Snede& a,bool boven){
        Lus l;
        if(a.a>0) l.push_back(rond?boog(a.begin,a.midden):Rand(a.begin));
        l.push_back(a.eind);
        for(std::size_t j=1;j<n;++j) l.emplace_back(v[j]+e*(boven?h:R(0)));
        m.vlak(boven?l:keer(l));
        m.opp=m.opp+grond-zin*delta(a);
    };
    kap(sneden.front(),false);
    kap(sneden.back(),true);
    m.inhoud=grond*h;
    m.opp=m.opp+omtrek*h;
    for(std::size_t i=1;i<sneden.size();++i){
        auto& a=sneden[i-1]; auto& b=sneden[i];
        R z=rij[i-1].p[k]-p[k],l=rij[i].p[k]-rij[i-1].p[k];
        eis(l>0,"dubbel verlooppeil");
        for(std::size_t j=0;j<n;++j){
            P x=v[j]+e*z,y=v[(j+1)%n]+e*z;
            m.vlak({j?x:a.eind,j+1<n?y:a.begin,j+1<n?y+e*l:b.begin,j?x+e*l:b.eind});
        }
        m.opp=m.opp-l*(a.a+a.b+b.a+b.b)/2;
        if(rond){
            m.inhoud=m.inhoud-zin*l*(tangent-hoek)*(a.r*a.r+a.r*b.r+b.r*b.r)/3;
            if(a.r+b.r==0) continue;
            m.opp=m.opp+boogopp(a.r,b.r,l,hoek);
            if(a.r==0) m.verloop({boog(b.eind,b.midden),b.begin,a.eind});
            else if(b.r==0) m.verloop({boog(a.begin,a.midden),a.eind,b.begin});
            else m.verloop({boog(a.begin,a.midden),a.eind,boog(b.eind,b.midden),b.begin});
        } else {
            m.inhoud=m.inhoud-zin*l*(2*a.a*a.b+a.a*b.b+b.a*a.b+2*b.a*b.b)/12;
            if(o.met_hoek || (a.a==b.a && a.b==b.b)){
                m.opp=m.opp+l*wortel(a.a*a.a+a.b*a.b);
                m.vlak({a.begin,a.eind,b.eind,b.begin});
            } else {
                m.opp=m.opp+afschuinopp(l,a.a,a.b,b.a,b.b);
                m.stukken.push_back({"bilineair",{},{},0,0,{{a.begin,a.eind,b.eind,b.begin}},m.deel});
            }
        }
    }
    return true;
}
}
