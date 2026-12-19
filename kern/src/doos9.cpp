// Dozen met openingen, afrondingen, lossing en wanddikte in het lusmodel.
#include "model9.h"
#include <set>

namespace wkern::bew {
namespace {
// Bij een opening blijven de coördinaten van dat grensvlak staan.
// Een positieve boogverschuiving voegt de normaalbundel toe van elk
// geselecteerd vlak, ribbenpaar en drievlakshoek.
using Keus=std::array<bool,6>;
constexpr Keus alles{true,true,true,true,true,true};
P richting(int f){return as(f/2)*(f%2?1:-1);}
R peil(const P& a,const P& b,int f){return (f%2?b:a)[f/2];}
P hoek(const P& a,const P& b,int f,int g,int h){
    P p;
    for(int k:{f,g,h}) p[k/2]=peil(a,b,k);
    return p;
}
std::array<int,4> rond(int f){
    int u=(f/2+1)%3*2,v=(f/2+2)%3*2;
    if(f%2==0) std::swap(u,v);
    return {v,u+1,v+1,u};
}
Lus rechthoek(P a,P b,int f){
    auto r=rond(f);
    Lus l;
    for(int i=0;i<4;++i) l.push_back(hoek(a,b,f,r[(i+3)%4],r[i]));
    return l;
}
struct Doos {
    P a,b;
    R r;
    Keus k;
    Doos(P x,P y,Keus keus,R d,bool snij):a(x),b(y),r(snij||d<0?R(0):d),k(keus){
        for(int i=0;i<3;++i){
            if(k[2*i]) a[i]=a[i]-(d-r);
            if(k[2*i+1]) b[i]=b[i]+d-r;
        }
    }
    bool leeg()const{
        for(int i=0;i<3;++i) if(b[i]<=a[i]) return true;
        return false;
    }
    R opp(int f)const{
        int u=(f/2+1)%3,v=(f/2+2)%3;
        R x=b[u]-a[u],y=b[v]-a[v];
        int i=k[2*u]+k[2*u+1],j=k[2*v]+k[2*v+1];
        return x*y+(x*j+y*i)*r+pi()*r*r*i*j/4;
    }
    void huid(Model& m,int zin,std::vector<Lus> onder={},std::vector<Lus> boven={})const{
        P d=b-a;
        R inhoud=d[0]*d[1]*d[2];
        auto lus=[&](Lus l,int s){return s*zin>0?l:keer(l);};
        for(int f=0;f<6;++f) if(k[f]){
            int u=(f/2+1)%3,v=(f/2+2)%3;
            R a0=d[u]*d[v];
            inhoud=inhoud+a0*r;
            if(a0==0) continue;
            auto l=rechthoek(a,b,f);
            for(auto& e:l) e.p=e.p+richting(f)*r;
            m.vlak(lus(l,1),f==4?onder:f==5?boven:std::vector<Lus>{});
            m.opp=m.opp+a0;
        }
        if(r>0){
            for(int j=0;j<3;++j) if(d[j]>0){
                for(int u:{0,1}) for(int v:{0,1}){
                    int f=(j+1)%3*2+u,g=(j+2)%3*2+v;
                    if(!k[f] || !k[g]) continue;
                    P p=hoek(a,b,f,g,j*2),q=p+as(j)*d[j],s=richting(f)*r,t=richting(g)*r;
                    m.cilinder(lus({boog(p+s,p),p+t,boog(q+t,q),q+s},u==v?1:-1),p,as(j),r);
                    inhoud=inhoud+pi()*r*r*d[j]/4;
                    m.opp=m.opp+pi()*r*d[j]/2;
                }
            }
            for(int x:{0,1}) for(int y:{2,3}) for(int z:{4,5}) if(k[x]&&k[y]&&k[z]){
                P p=hoek(a,b,x,y,z);
                int s=(x+y+z)%2?1:-1;
                m.bol(lus({boog(p+richting(x)*r,p),boog(p+richting(y)*r,p),boog(p+richting(z)*r,p)},s),p,r);
                inhoud=inhoud+pi()*r*r*r/6;
                m.opp=m.opp+pi()*r*r/2;
            }
        }
        m.inhoud=m.inhoud+zin*inhoud;
    }
    // Volg op een openingsvlak één aaneengesloten reeks wanden.
    // Bij twee aangrenzende openingen eindigt de lus op hun snijlijn.
    Lus pad(int f,int start,int n)const{
        auto rij=rond(f);
        Lus l;
        for(int i=start;i<start+n;++i){
            int g=rij[i%4],h=rij[(i+1)%4];
            l.push_back(hoek(a,b,f,rij[(i+3)%4],g)+richting(g)*r);
            P c=hoek(a,b,f,g,h),q=c+richting(g)*r;
            if(!k[h]) l.push_back(q);
            else if(r>0) l.push_back(boog(q,c));
        }
        return l;
    }
    void sluit(Model& m,const Doos& binnen)const{
        huid(m,1);
        if(k==alles) m.deel=-1;
        binnen.huid(m,-1);
        m.deel=0;
        for(int f=0;f<6;++f) if(!k[f]){
            auto rij=rond(f);
            if(std::all_of(rij.begin(),rij.end(),[&](int i){return k[i];}))
                m.vlak(pad(f,0,4),{keer(binnen.pad(f,0,4))});
            else for(int i=0;i<4;++i) if(k[rij[i]] && !k[rij[(i+3)%4]]){
                int n=1;
                while(k[rij[(i+n)%4]]) ++n;
                auto l=pad(f,i,n),g=keer(binnen.pad(f,i,n));
                // keer begint in het oorspronkelijke beginpunt. Zet
                // bij een open pad dat punt achteraan.
                std::rotate(g.begin(),g.begin()+1,g.end());
                l.insert(l.end(),g.begin(),g.end());
                m.vlak(l);
            }
            m.opp=m.opp+opp(f)-binnen.opp(f);
        }
    }
    // Doorsnede aan het einde van een deelafronding. Aan twee
    // gekozen wanden sluit een kwartcirkel op de ribbencilinder.
    void deksel(Model& m,int f)const{
        auto rij=rond(f);
        Lus l;
        for(int i=0;i<4;++i){
            int g=rij[i],h=rij[(i+1)%4];
            P p=hoek(a,b,f,g,h);
            if(k[g] && k[h]){
                l.push_back(boog(p+richting(g)*r,p));
                l.emplace_back(p+richting(h)*r);
            } else l.emplace_back(p+richting(g)*(k[g]?r:R(0))+richting(h)*(k[h]?r:R(0)));
        }
        m.vlak(l);
        m.opp=m.opp+opp(f);
    }
    void dicht(Model& m)const{
        huid(m,1);
        for(int i=0;i<6;++i) if(!k[i]) deksel(m,i);
    }
};
Keus kies(const P& a,const P& b,const Op& o){
    Keus k{};
    for(auto& p:o.punten){
        int f=-1;
        for(int i=0;i<3;++i){
            if(p[i]>a[i] && p[i]<b[i]) continue;
            if(f!=-1 || (p[i]!=a[i] && p[i]!=b[i])) throw NietOndersteund("vlakpunt buiten doosvlak");
            f=i*2+(p[i]==b[i]);
        }
        if(f==-1) throw NietOndersteund("vlakpunt binnen doos");
        k[f]=true;
    }
    return k;
}
std::vector<std::array<int,2>> ribben(P a,P b,const Op& o){
    std::vector<std::array<int,2>> rij;
    for(auto& [p,q]:o.randen){
        int j=-1;
        std::array<int,2> paar{};
        int n=0;
        for(int i=0;i<3;++i){
            if(p[i]==q[i] && (p[i]==a[i] || p[i]==b[i]) && n<2) paar[n++]=2*i+(p[i]==b[i]);
            else if(j==-1 && std::min(p[i],q[i])==a[i] && std::max(p[i],q[i])==b[i]) j=i;
            else return {};
        }
        if(n!=2) return {};
        if(std::find(rij.begin(),rij.end(),paar)==rij.end()) rij.push_back(paar);
    }
    return rij;
}

// Zijn alle ribben tussen de betrokken vlakken gekozen, dan is de
// rolbolconstructie een erosie en groei op precies die vlakken.
// Dit omvat ook één drievlakshoek en de drie eindbogen ertegenover.
bool alle_ribben(const std::vector<std::array<int,2>>& rij,Keus& k){
    for(auto& paar:rij) for(int f:paar) k[f]=true;
    std::size_t n=0;
    for(int f=0;f<6;++f) for(int g=f+1;g<6;++g)
        if(f/2!=g/2 && k[f] && k[g]) ++n;
    return rij.size()==n;
}
bool bolhoeken(Model& m,P a,P b,const Op& o){
    auto rij=ribben(a,b,o);
    Keus k{};
    if(rij.size()<3 || !alle_ribben(rij,k)) return false;
    Doos kern(a,b,k,-o.d,true);
    if(k==alles){
        groeidoos(m,kern.a,kern.b,o.d);
        return true;
    }
    if(kern.leeg()) return false;
    Doos(kern.a,kern.b,k,o.d,false).dicht(m);
    return true;
}

// Projectie op de kern van een afgeronde doos. Elk overschreden
// steunvlak levert één bit. Twee bits wijzen een kwartcilinder aan,
// drie een boloctant. Op een raaknaad is de keuze niet eenduidig.
struct Projectie {
    int steun=0,deksel=-1;
    R kwadraat;
    bool naad=false;
    Projectie(const Doos& kern,const P& p){
        for(int f=0;f<6;++f){
            int j=f/2;
            R x=f%2?p[j]-kern.b[j]:kern.a[j]-p[j];
            if(x<0) continue;
            if(!kern.k[f]){
                if(x>0 || deksel!=-1) throw NietOndersteund("vlakpunt buiten de open dooszijde");
                deksel=f;
            } else if(x==0) naad=true;
            else{
                steun|=1<<f;
                kwadraat=kwadraat+x*x;
            }
        }
    }
    int vlak(R r)const{
        if(deksel>=0) return !steun || kwadraat<r*r ? deksel:-1;
        if(!naad && kwadraat==r*r)
            for(int f=0;f<6;++f) if(steun==(1<<f)) return f;
        return -1;
    }
};
std::set<int> rondvlakken(Keus k){
    std::set<int> uit;
    for(int f=0;f<6;++f) if(k[f])
        for(int g=f+1;g<6;++g) if(k[g] && f/2!=g/2) uit.insert((1<<f)|(1<<g));
    for(int x:{0,1}) for(int y:{2,3}) for(int z:{4,5})
        if(k[x] && k[y] && k[z]) uit.insert((1<<x)|(1<<y)|(1<<z));
    return uit;
}
// Volledige raakring aan een eindvlak. In de doorsnede loodrecht op
// de omtrek is het profiel een kwartcirkel, ook langs de hoekbogen.
bool kapketen(const Doos& kern,R r,const Op& ring,const Op& keuze){
    if(ring.soort!="afrond" || !ring.verloop.empty() || ring.randen.empty() ||
       ring.d<=0 || ring.d>=r || keuze.soort!="verwijder") return false;
    int j=0;
    while(j<3 && kern.k[2*j] && kern.k[2*j+1]) ++j;
    if(j==3 || kern.k[2*j] || kern.k[2*j+1] ||
       std::count(kern.k.begin(),kern.k.end(),true)!=4 || kern.b[j]-kern.a[j]<=ring.d) return false;
    int f=2*j+(ring.randen.front()[0][j]==kern.b[j]);
    auto lus=Doos(kern.a,kern.b,kern.k,r,false).pad(f,0,4);
    if(ring.randen.size()!=lus.size()) return false;
    for(std::size_t i=0;i<lus.size();++i){
        auto& a=lus[i].p;
        auto& b=lus[(i+1)%lus.size()].p;
        auto past=[&](const auto& paar){
            for(int k=0;k<3;++k)
                if(std::min(a[k],b[k])!=std::min(paar[0][k],paar[1][k]) ||
                   std::max(a[k],b[k])!=std::max(paar[0][k],paar[1][k])) return false;
            return true;
        };
        if(std::none_of(ring.randen.begin(),ring.randen.end(),past)) return false;
    }
    R d=ring.d,z=peil(kern.a,kern.b,f);
    std::set<int> gezien;
    for(auto& p:keuze.punten){
        Projectie q(kern,p);
        if(q.deksel>=0 || q.naad || !q.steun || !gezien.insert(q.steun).second) return false;
        R u=wortel(q.kwadraat)-(r-d),v=d+(f%2?1:-1)*(p[j]-z);
        if(u<=0 || v<=0 || u*u+v*v!=d*d) return false;
    }
    return gezien.size()==lus.size();
}
// Een doorsnede op z verschuift elke gekozen steunlijn met
// (z-z0) tan(h) naar binnen. Stop precies bij de eerste breedte nul.
// Op die hoogte delen de zijvlakken één top of een nok.
bool lossing(Model& m,P a,P b,const Op& o){
    int k=-1;
    for(int j=0;j<3;++j) if(o.richting[j]!=0){
        if(k!=-1) return false;
        k=j;
    }
    auto keus=kies(a,b,o);
    if(k<0 || keus==Keus{} || keus[2*k] || keus[2*k+1]) return false;
    auto r=rond(2*k+1);
    const int zin=teken(o.richting[k]);
    const R z0=o.neutraal[k];
    R t=o.hoekgraden==0?R(0):abs(o.hoekgraden)==45?R(teken(o.hoekgraden)):tan(pi()*o.hoekgraden/180);
    t=t*zin;
    int x=(k+1)%3,y=(k+2)%3;
    int n=keus[2*x]+keus[2*x+1],q=keus[2*y]+keus[2*y+1];
    R w=b[x]-a[x],h=b[y]-a[y];
    R grens=!n?h/q:!q?w/n:std::min(w/n,h/q);
    auto stap=[&](R z){return o.scheiding && zin*(z-z0)<0 ? R(0):t*(z-z0);};
    R l=a[k],u=b[k],dl=stap(l),du=stap(u);
    if(dl>=grens && du>=grens) throw NietOndersteund("lossing neemt de volledige doos weg");
    if(dl>=grens){l=z0+grens/t;dl=grens;}
    if(du>=grens){u=z0+grens/t;du=grens;}
    auto sectie=[&](R z,R d){
        P p=a,s=b;
        for(int j:{x,y}){
            if(keus[2*j]) p[j]=p[j]+d;
            if(keus[2*j+1]) s[j]=s[j]-d;
        }
        s[k]=z;
        return rechthoek(p,s,2*k+1);
    };
    auto opp=[&](R d){return (w-n*d)*(h-q*d);};
    auto band=[&](R z,R e,R d,R f){
        auto p=sectie(z,d),s=sectie(e,f);
        R hoogte=e-z,schuin=wortel(hoogte*hoogte+(d-f)*(d-f));
        m.inhoud=m.inhoud+hoogte*(opp(d)+4*opp((d+f)/2)+opp(f))/6;
        for(int j=0;j<4;++j){
            int i=(j+1)%4;
            int aantal=j%2?q:n;
            R breed=j%2?h:w;
            Lus lus{p[j]};
            if(breed>d*aantal) lus.push_back(p[i]);
            lus.push_back(s[i]);
            if(breed>f*aantal) lus.push_back(s[j]);
            m.vlak(lus);
            m.opp=m.opp+(keus[r[j]]?schuin:hoogte)*(breed-aantal*(d+f)/2);
        }
    };
    if(o.scheiding && l<z0 && z0<u){band(l,z0,dl,0);band(z0,u,0,du);}
    else band(l,u,dl,du);
    if(dl<grens) m.vlak(keer(sectie(l,dl)));
    if(du<grens) m.vlak(sectie(u,du));
    m.opp=m.opp+opp(dl)+opp(du);
    return true;
}

bool flens(Model& m,P a,P b,const Op& o,const Op& v){
    if(v.snij || !o.verloop.empty()) return false;
    auto rij=ribben(a,b,o);
    if(rij.size()!=1) return false;
    auto [f,g]=rij.front();
    int j=3-f/2-g/2;
    R r=o.d;
    for(int h:{f,g}) (h%2?b:a)=(h%2?b:a)-richting(h)*r;
    Keus k{}; k[f]=k[g]=true;
    bool rondvlak=false;
    Keus vlak{};
    for(auto& p:v.punten){
        if(p[j]<=a[j] || p[j]>=b[j]) return false;
        P c=hoek(a,b,f,g,j*2);
        auto u=dot(p-c,richting(f)),w=dot(p-c,richting(g));
        if(u>0 && w>0 && abs(u*u+w*w-r*r)<r*r/500000000) rondvlak=true;
        else if(u==r && w<0 && w>a[g/2]-b[g/2]) vlak[f]=true;
        else if(w==r && u<0 && u>a[f/2]-b[f/2]) vlak[g]=true;
        else return false;
    }
    if(!rondvlak || vlak!=k) return false;
    Doos buiten(a,b,k,r+(v.zijde=="binnen"?R(0):v.d),false);
    Doos binnen(a,b,k,r-(v.zijde=="buiten"?R(0):v.d),false);
    if(binnen.leeg()) return false;
    buiten.sluit(m,binnen);
    return true;
}
}
void groeidoos(Model& m,P a,P b,R r,std::vector<Lus> onder,std::vector<Lus> boven){
    for(int j=0;j<3;++j) if(b[j]<a[j] || r<0) throw NietOndersteund("lege kern van afronding");
    Doos(a,b,alles,r,false).huid(m,1,onder,boven);
}
bool editdoos9(const Ops& ops,Model& m){
    if(ops.size()<2 || ops.size()>4 || ops.front().vorm!="box" || ops.front().draai) return false;
    const auto& edit=ops.back();
    if(edit.punten.empty()) return false;
    P a=ops.front().hoek,b=a+ops.front().maten;
    Keus k{};
    R r;
    if(ops.size()>2){
        const auto& o=ops[1];
        if(o.soort!="afrond" || !o.verloop.empty() || o.d<=0) return false;
        auto rij=ribben(a,b,o);
        if(rij.empty() || rij.size()!=o.randen.size() || !alle_ribben(rij,k)) return false;
        r=o.d;
    }
    Doos kern(a,b,k,-r,true);
    if(kern.leeg()) return false;
    if(ops.size()==4){
        if(!kapketen(kern,r,ops[2],edit)) return false;
    } else if(edit.soort=="verwijder"){
        auto over=rondvlakken(k);
        for(auto& p:edit.punten){
            Projectie q(kern,p);
            if(q.deksel>=0 || q.naad || q.kwadraat!=r*r || !over.erase(q.steun)) return false;
        }
        // Laat de vlakken op hun oude peil doorlopen. De overgebleven
        // dragers moeten precies alle vereiste cilinders en bollen geven.
        Keus rest{};
        for(int s:over) for(int f=0;f<6;++f) if(s&(1<<f)) rest[f]=true;
        if(rondvlakken(rest)!=over) return false;
        kern=Doos(a,b,rest,-r,true);
    } else if(edit.soort=="verplaats" || edit.soort=="verschuif"){
        Keus gekozen{};
        for(auto& p:edit.punten){
            int f=Projectie(kern,p).vlak(r);
            if(f<0 || gekozen[f]) return false;
            gekozen[f]=true;
        }
        // De plaats van het raakvlak en het peil van de kern veranderen
        // evenveel. De rolstraal en de twee raakvoorwaarden blijven gelden.
        for(int f=0;f<6;++f) if(gekozen[f]){
            auto& x=(f%2?kern.b:kern.a)[f/2];
            x=x+(edit.soort=="verplaats"?edit.schuif[f/2]:(f%2?edit.d:-edit.d));
        }
        if(kern.leeg()) return false;
    } else return false;
    Doos(kern.a,kern.b,kern.k,r,false).dicht(m);
    return true;
}
bool doos9(const Ops& ops,Model& m){
    auto& x=ops.front();
    if(x.vorm!="box" || x.draai || ops.size()<2) return false;
    auto& o=ops.back();
    P a=x.hoek,b=a+x.maten;
    if(ops.size()==3 && o.soort=="afrond" && o.verloop.empty() &&
       ops[1].soort=="min" && ops[1].vorm=="box" && !ops[1].draai){
        // Een bolhoek van een geheel omsloten uitsparing is het
        // complement van dezelfde bewerking op de binnenste doos.
        P p=ops[1].hoek,q=p+ops[1].maten;
        for(int j=0;j<3;++j) if(p[j]<=a[j] || q[j]>=b[j]) return false;
        if(!bolhoeken(m,p,q,o)) return false;
        for(auto& stuk:m.stukken){
            stuk.deel=-1;
            for(auto& lus:stuk.lussen) lus=keer(std::move(lus));
        }
        m.inhoud=-m.inhoud;
        Doos(a,b,alles,0,true).huid(m,1);
        return true;
    }
    if(ops.size()==3 && ops[1].soort=="afrond" && o.soort=="verdik") return flens(m,a,b,ops[1],o);
    if(ops.size()!=2) return false;
    if(o.soort=="lossing") return lossing(m,a,b,o);
    if(o.soort=="afrond" && o.verloop.empty()) return bolhoeken(m,a,b,o);
    if(o.soort=="offset"){
        Doos uit(a,b,alles,o.d,o.snij);
        if(uit.leeg()) throw NietOndersteund("lege offset");
        uit.huid(m,1);
    } else if(o.soort=="schil" || o.soort=="verdik"){
        Keus k=kies(a,b,o);
        if(o.soort=="schil") for(auto& z:k) z=!z;
        if(k==Keus{}) throw NietOndersteund("geen plaatvlakken");
        Doos buiten(a,b,k,o.zijde=="binnen"?R(0):o.d,o.snij);
        Doos binnen(a,b,k,o.zijde=="buiten"?R(0):-o.d,o.snij);
        if(binnen.leeg() && o.zijde=="beide") throw NietOndersteund("binnenplaat voorbij de overzijde");
        if(binnen.leeg()) Doos(a,b,alles,0,true).huid(m,1);
        else {
            // Twee tegenoverliggende platen zonder verbindende wand
            // hebben elk een eigen gesloten buitenschil.
            if(std::count(k.begin(),k.end(),true)==2) for(int j=0;j<3;++j) if(k[2*j] && k[2*j+1]){
                auto p=a,q=b;
                p[j]=a[j]-(o.zijde=="binnen"?R(0):o.d);
                q[j]=binnen.a[j];
                Doos(p,q,alles,0,true).huid(m,1);
                m.deel=1;
                p[j]=binnen.b[j];
                q[j]=b[j]+(o.zijde=="binnen"?R(0):o.d);
                Doos(p,q,alles,0,true).huid(m,1);
                return true;
            }
            buiten.sluit(m,binnen);
        }
    } else return false;
    return true;
}
}
