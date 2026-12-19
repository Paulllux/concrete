// Verenigingen als NURBS-schil: veelhoek met schijven, cilinder op schijf, omwenteling met cilinders.
#include "nurbs.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
using parameters::W;

bool is(const W& w,const char* naam,std::size_t n) {
    return w.a.size()==n && w.a.front().s==naam;
}
double getal(const W& w) {
    eis(w.soort=='#',"maat ontbreekt bij vereniging");
    const double x=std::stod(w.s);
    eis(std::isfinite(x),"ongeldige maat bij vereniging");
    return x;
}
P punt(const W& w,int n=3) {
    eis(w.a.size()==std::size_t(n),"verkeerd aantal coördinaten");
    return {getal(w.a[0]),getal(w.a[1]),n==3?getal(w.a[2]):0};
}

// Rationale cirkelboog in de basis x,y, ook voor bogen groter dan π.
Kromme cirkel(P c,P x,P y,double hoek) {
    const int n=int(std::ceil(std::abs(hoek)/(pi/2)));
    eis(n>0,"cirkelboog met samenvallende einden");
    const double stap=hoek/n,w=wis::cos(stap/2);
    auto straal=[&](double t){return x*wis::cos(t)+y*wis::sin(t);};
    Lus bogen;
    for (int i=0;i<n;++i)
        bogen.push_back(bezier({c+straal(i*stap),c+straal((i+.5)*stap)/w,
                                c+straal((i+1)*stap)},{1,w,1}));
    return keten(bogen);
}
Kromme boog(P c,P a,P b,bool links) {
    const P x=a-c,y={-x.y,x.x,0};
    double hoek=wis::atan2(dot(y,b-c),dot(x,b-c));
    if (links && hoek<0) hoek+=2*pi;
    if (!links && hoek>0) hoek-=2*pi;
    return cirkel(c,x,y,hoek);
}

// Verenig een convexe veelhoek met onderling gescheiden schijven.
// Iedere schijf mag een aaneengesloten reeks hoekpunten bedekken.
// De twee kruisingen met de omtrek leveren de holle hoeken.
struct Contact {
    P lijn,boog,midden;
    bool gevonden=false;
};
struct Schijf {
    P c;
    double r,top;
    Contact in,uit;
};
struct Randdeel {
    Kromme k;
    const Schijf* schijf=nullptr;
};
std::vector<Randdeel> verenig(const std::vector<P>& p,std::vector<Schijf>& schijven,double afrond) {
    eis(p.size()>=3 && afrond>=0,"ongeldige schets of afronding");
    for (auto& s:schijven) {
        eis(s.r>0,"niet-positieve schijfstraal");
        for (auto& t:schijven) if (&s!=&t)
            eis(norm(s.c-t.c)>s.r+t.r+4*afrond,"schijven of hun afrondingen kunnen elkaar raken");
    }
    struct Snede { double plaats; Schijf* schijf; bool in; };
    std::vector<std::vector<Snede>> sneden(p.size());
    for (std::size_t i=0;i<p.size();++i) {
        const P a=p[i],b=p[(i+1)%p.size()];
        const double l=norm(b-a);
        eis(l>0,"samengevallen hoekpunten in schets");
        const P d=(b-a)/l,n={d.y,-d.x,0};
        for (std::size_t j=2;j<p.size();++j)
            eis(dot(p[(i+j)%p.size()]-a,n)<0,"verwacht strikt convexe veelhoek tegen de klok in");
        for (auto& s:schijven) {
            double h=dot(a-s.c,n),t=dot(s.c-a,d);
            eis(h>=-1e-12*s.r,"schijfcentrum buiten de veelhoek");
            h=std::max(0.,h);
            eis(std::abs(norm(a-s.c)-s.r)>1e-9,"schijf snijdt de schets in een hoekpunt");
            eis(h!=s.r || t<=0 || t>=l,"schijf raakt de schets tangentieel");
            if (h>=s.r) continue;
            const double half=std::sqrt((s.r-h)*(s.r+h));
            // Raakcirkels hebben hun middelpunt op de buitenwaarts
            // verschoven lijn én op de met dezelfde straal vergrote cirkel.
            const double breed=std::sqrt((s.r-h)*(s.r+h+2*afrond));
            for (int zin:{-1,1}) {
                if (t+zin*half<=0 || t+zin*half>=l) continue;
                const double u=t+zin*breed;
                eis(u>0 && u<l,"afronding loopt voorbij een hoekpunt");
                Contact& k=zin<0?s.in:s.uit;
                eis(!k.gevonden,"schijf snijdt de omtrek meer dan tweemaal");
                k.lijn=a+d*u;
                k.midden=k.lijn+n*afrond;
                k.boog=s.c+(k.midden-s.c)*(s.r/(s.r+afrond));
                k.gevonden=true;
                sneden[i].push_back({u,&s,zin<0});
            }
        }
    }
    for (auto& s:schijven)
        eis(s.in.gevonden && s.uit.gevonden,"schijf moet twee zijden of een deel van een zijde doorsnijden");
    std::vector<Randdeel> rand;
    for (std::size_t i=0;i<p.size();++i) {
        auto& rij=sneden[i];
        std::stable_sort(rij.begin(),rij.end(),[](auto& a,auto& b){return a.plaats<b.plaats;});
        P a=p[i];
        bool vrij=true;
        for (auto& s:schijven) if (norm(a-s.c)<s.r) vrij=false;
        for (auto& k:rij) {
            auto& s=*k.schijf;
            eis(vrij==k.in,"overlappende afrondingen in de schets");
            if (vrij) {
                rand.push_back({lijn(a,s.in.lijn)});
                if (afrond>0) rand.push_back({boog(s.in.midden,s.in.lijn,s.in.boog,false)});
                rand.push_back({boog(s.c,s.in.boog,s.uit.boog,true),&s});
                if (afrond>0) rand.push_back({boog(s.uit.midden,s.uit.boog,s.uit.lijn,false)});
            } else a=s.uit.lijn;
            vrij=!vrij;
        }
        if (vrij) rand.push_back({lijn(a,p[(i+1)%p.size()])});
    }
    return rand;
}

Kromme op_hoogte(Kromme k,double z) {
    for (auto& p:k.p) p.z=z;
    return k;
}
// Een coaxiale cilinder op een schijf verlengt het gemeenschappelijke
// mantelvlak zonder naad op het peil van de extrusie. De complementaire
// boog begrenst zowel het bovenvlak als het toegevoegde mantelstuk.
void extrudeer(Lichaam& g,const std::vector<Randdeel>& rand,double laag,double hoog) {
    Lus onder,boven;
    for (auto& deel:rand) {
        auto a=op_hoogte(deel.k,laag),b=op_hoogte(deel.k,hoog);
        onder.push_back(a);
        if (!deel.schijf || deel.schijf->top==hoog) {
            boven.push_back(b);
            if (a.g==1)
                g.vlak({a,lijn(a.p.back(),b.p.back()),keer(b),lijn(b.p.front(),a.p.front())});
            else g.voeg(regel(a,b));
            continue;
        }
        auto& s=*deel.schijf;
        auto c=op_hoogte(deel.k,s.top);
        auto binnen=boog(s.c,s.uit.boog,s.in.boog,true);
        auto d=op_hoogte(binnen,hoog),e=op_hoogte(binnen,s.top);
        boven.push_back(keer(d));
        g.cilinder(s.c,{0,0,1},s.r,
                   {a,lijn(a.p.back(),b.p.back()),lijn(b.p.back(),c.p.back()),keer(c),
                    lijn(c.p.front(),b.p.front()),lijn(b.p.front(),a.p.front())});
        g.voeg(regel(d,e));
        g.vlak({c,e});
    }
    g.vlak(keer(onder));
    g.vlak(boven);
}

void schets(Lichaam& g,const std::vector<W>& ops) {
    std::vector<P> p;
    for (auto& w:ops[1].a[1].a[1].a) p.push_back(punt(w,2));
    std::vector<Schijf> schijven;
    std::size_t i=2;
    while (i<ops.size() && is(ops[i],"plus",2) && is(ops[i].a[1],"schijf",3)) {
        auto& w=ops[i++].a[1].a;
        schijven.push_back({punt(w[1],2),getal(w[2]),0,{},{}});
    }
    double r=0;
    if (i<ops.size() && is(ops[i],"afrond",3) && ops[i].a[1].s=="hol") {
        r=getal(ops[i++].a[2]);
        eis(r>0 && !schijven.empty(),"geen holle hoeken of ongeldige straal");
    }
    eis(i<ops.size() && is(ops[i],"extrusie_z",3),"schets verwacht extrusie_z met peilen");
    const double laag=getal(ops[i].a[1]),hoog=getal(ops[i].a[2]);
    eis(hoog>laag,"ongeldige peilen bij extrusie_z");
    for (auto& s:schijven) s.top=hoog;
    for (++i;i<ops.size();++i) {
        eis(is(ops[i],"plus",2) && is(ops[i].a[1],"cilinder",6),"verwacht vereniging met cilinder");
        auto& w=ops[i].a[1].a;
        const P c={getal(w[1]),getal(w[2]),0};
        const double straal=getal(w[3]),van=getal(w[4]),tot=getal(w[5]);
        auto s=std::find_if(schijven.begin(),schijven.end(),[&](auto& t){return t.c==c && t.r==straal;});
        eis(s!=schijven.end() && van>=laag && van<=s->top && van<tot,
            "cilinder moet aansluiten op een cirkelboog met dezelfde as en straal");
        s->top=std::max(tot,s->top);
    }
    extrudeer(g,verenig(p,schijven,r),laag,hoog);
}

// Verenig een omwenteling van een cirkelschijf met rechte cilinders
// die in de eindstanden van de schijf aansluiten. In het lokale stelsel
// draait de xz-schijf over een positieve hoek om z.
void draai_schijf(Lichaam& g,const std::vector<W>& ops) {
    auto& w=ops[1].a[1].a;
    const P midden=punt(w[1]),o=punt(w[3]),as=punt(w[4]);
    const double R=norm(midden-o),r=getal(w[2]),hoek=getal(w[5])*pi/180;
    eis(R>0 && r>0 && norm(as)>0 && hoek>0 && hoek<pi,"draaiing vraagt positieve stralen en hoek onder 180 graden");
    const P x=(midden-o)/R,z=as/norm(as),y=kruis(z,x);
    eis(std::abs(dot(x,z))<1e-13,"schijfcentrum moet in het normaalvlak door de asoorsprong liggen");
    const P eind=x*wis::cos(hoek)+y*wis::sin(hoek),raak=kruis(z,eind);
    const P steun[]={midden,o+eind*R},richting[]={y*(-1),raak};
    double lengte[2]={};
    for (std::size_t i=2;i<ops.size();++i) {
        eis(is(ops[i],"plus",2) && is(ops[i].a[1],"cilinder_tussen",4),"verwacht aansluitende cilinder");
        auto& c=ops[i].a[1].a;
        P a=punt(c[1]),b=punt(c[2]);
        eis(getal(c[3])==r,"straal van de cilinder wijkt af van de schijf");
        bool past=false;
        for (int j:{0,1}) {
            double u=dot(a-steun[j],richting[j]),v=dot(b-steun[j],richting[j]);
            if (norm(a-steun[j]-richting[j]*u)>1e-9 || norm(b-steun[j]-richting[j]*v)>1e-9) continue;
            if (u>v) std::swap(u,v);
            if (u<-1e-9 || u>lengte[j]+1e-9 || v<=u) continue;
            lengte[j]=std::max(lengte[j],v);
            past=true;
            break;
        }
        eis(past,"cilinder sluit niet tangentieel op een eindschijf aan");
    }
    // Knip de meridiaan op de as. Bij een negatieve radiale
    // coördinaat valt het meegedraaide deel in de twee cilinders.
    // Hun mantels snijden elkaar in het bissectricevlak. Op straal
    // u heeft de snede dezelfde projectie u op x en op eind.
    if (R<r) {
        double nodig=(r-R)*std::max(1.,wis::tan(hoek/2));
        eis(std::min(lengte[0],lengte[1])>nodig,"de overlap reikt tot voorbij een cilindereinde");
    }
    const double grens=R<r?wis::acos(-R/r):pi;
    Lus kap[2];
    auto stuk=[&](double a,double b,bool binnen) {
        const P start={wis::cos(a)*r,0,wis::sin(a)*r};
        auto k=cirkel({R,0,0},start,{-start.z,0,start.x},b-a);
        if (R<=r) {
            if (a!=0) k.p.front().x=0;
            if (b!=0) k.p.back().x=0;
        }
        if (!binnen) {
            auto lap=draai(k,0,hoek);
            for (auto& rij:lap.p) for (auto& p:rij) p=o+x*p.x+y*p.y+z*p.z;
            g.voeg(lap);
        }
        for (int j:{0,1}) {
            const P d=j?eind:x;
            auto begin=k,slot=k;
            for (auto& p:begin.p)
                p=o+(binnen?(x+eind)/(1+dot(x,eind)):d)*p.x+z*p.z;
            for (auto& p:slot.p) p=o+d*p.x+z*p.z+richting[j]*lengte[j];
            if (lengte[j]>0) g.voeg(j?regel(slot,begin):regel(begin,slot));
            kap[j].push_back(slot);
        }
    };
    if (R==r) {
        stuk(-grens,0,false);
        stuk(0,grens,false);
    } else stuk(-grens,grens,false);
    if (R<r) stuk(grens,2*pi-grens,true);
    g.vlak(kap[0]);
    g.vlak(keer(kap[1]));
}
}

bool verbinden(Lichaam& g,const parameters::W& recept) {
    const auto& ops=recept.a;
    if (ops.size()<2) return false;
    if (is(ops[1],"schets",2) && is(ops[1].a[1],"veelhoek",2)) schets(g,ops);
    else if (is(ops[1],"basis",2) && is(ops[1].a[1],"draai_schijf",6)) draai_schijf(g,ops);
    else return false;
    return true;
}
}
