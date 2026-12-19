#include "model9.h"
#include <utility>

// Prisma's met een niet-convexe omtrek. Alle profielen lopen met het
// materiaal links, ook die van doorlopende en blinde uitsparingen.
namespace wkern::bew {
namespace {
using Pad=std::vector<P>;
using Index=std::size_t;
Lus zin(Lus l,int teken) { return teken>0?std::move(l):keer(std::move(l)); }
R deelopp(const Pad& p,const P& e) {
    R a;
    for (Index i=0;i<p.size();++i)
        a=a+dot(kruis(p[i],p[(i+1)%p.size()]),e);
    return a/2;
}

// Verdeel de projectie van de dozen op alle x- en y-lijnen en volg
// de grens van de bezette cellen. Een contact in een punt is niet regulier.
std::vector<Pad> omtrekken(const Ops& ops,Index n,int k) {
    const int x=(k+1)%3,y=(k+2)%3;
    auto rooster=[&](int a) {
        std::vector<R> t;
        for (Index i=0;i<n;++i) {
            t.push_back(ops[i].hoek[a]);
            t.push_back(ops[i].hoek[a]+ops[i].maten[a]);
        }
        std::stable_sort(t.begin(),t.end());
        t.erase(std::unique(t.begin(),t.end()),t.end());
        return t;
    };
    const auto u=rooster(x),v=rooster(y);
    const auto w=u.size(),h=v.size();
    std::vector<bool> bezet(w*h);
    for (Index j=0;j+1<h;++j) for (Index i=0;i+1<w;++i) {
        bool b=false;
        for (Index a=0;a<n;++a) {
            auto& o=ops[a];
            bool in=o.hoek[x]<=u[i] && o.hoek[x]+o.maten[x]>=u[i+1] &&
                    o.hoek[y]<=v[j] && o.hoek[y]+o.maten[y]>=v[j+1];
            if (o.soort=="snij") b=b && in;
            else if (in) b=o.soort!="min";
        }
        bezet[j*w+i]=b;
    }
    const Index einde=w*h;
    std::vector<Index> volg(einde,einde);
    auto tak=[&](Index a,Index b) {
        eis(volg[a]==einde,"prisma met puntcontact");
        volg[a]=b;
    };
    for (Index j=0;j+1<h;++j) for (Index i=0;i+1<w;++i) {
        const auto a=j*w+i;
        if (!bezet[a]) continue;
        if (!j || !bezet[a-w]) tak(a,a+1);
        if (!bezet[a+1]) tak(a+1,a+w+1);
        if (!bezet[a+w]) tak(a+w+1,a+w);
        if (!i || !bezet[a-1]) tak(a+w,a);
    }
    std::vector<Pad> uit;
    for (Index a=0;a<einde;++a) if (volg[a]!=einde) {
        std::vector<Index> rij;
        Index i=a;
        do {
            eis(i<einde && volg[i]!=einde,"onderbroken prisma-omtrek");
            rij.push_back(i);
            i=std::exchange(volg[i],einde);
        } while (i!=a);
        auto& p=uit.emplace_back();
        for (Index j=0;j<rij.size();++j) {
            auto b=rij[j];
            if (rij[(j+1)%rij.size()]+rij[(j+rij.size()-1)%rij.size()]==2*b) continue;
            p.push_back(as(x)*u[b%w]+as(y)*v[b/w]);
        }
    }
    eis(!uit.empty(),"lege prisma-omtrek");
    return uit;
}

// Voor niet-aanliggende stukken wordt vooraf de vrije afstand bewezen.
// Bij snijverbindingen op een rechthoekig rooster geldt de maximumnorm.
R afstand2(const P& p,const P& a,const P& b) {
    P v=b-a;
    R t=dot(p-a,v)/dot(v,v);
    P h=p-(a+v*std::clamp(t,R(0),R(1)));
    return dot(h,h);
}
void ruimte(const Pad& p,const P& e,R d,bool haaks) {
    Index n=p.size();
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (!i && j+1==n) continue;
        const auto &a=p[i],&b=p[i+1],&c=p[j],&f=p[(j+1)%n];
        bool weg=false;
        for (int k=0;k<3;++k)
            if (std::max(a[k],b[k])+2*d<std::min(c[k],f[k]) ||
                std::max(c[k],f[k])+2*d<std::min(a[k],b[k])) weg=true;
        if (weg) continue;
        auto kant=[&](const P& l,const P& r,const P& x,const P& y) {
            return teken(dot(e,kruis(r-l,x-l)))*teken(dot(e,kruis(r-l,y-l)))>0;
        };
        eis(!haaks && (kant(a,b,c,f) || kant(c,f,a,b)) &&
            std::min({afstand2(a,c,f),afstand2(b,c,f),afstand2(c,a,b),afstand2(f,a,b)})>4*d*d,
            "afstand tussen niet-aanliggende prismaranden te klein");
    }
}

struct Hoek {
    P p,u,v,m;                 // punt, in- en uitgaande normaal, verstek bij s=1
    int q;                     // bol +1, hol -1
    R r,half,t;                // straal, halve draaihoek, tangens daarvan
};
struct Kop {
    P a,b,c;                   // begin, einde en middelpunt van een boog
    R r;
};
using Snede=std::vector<Kop>;
struct Profiel {
    P e;
    std::vector<Hoek> h;
    R A,L;
    Profiel(const Pad& p,P asrichting):e(asrichting),A(deelopp(p,e)) {
        const auto n=p.size();
        eis(n>=3 && A!=0,"ontaard prismaprofiel");
        for (Index i=0;i<n;++i) {
            P a=p[i]-p[(i+n-1)%n],b=p[(i+1)%n]-p[i];
            R det=dot(e,kruis(a,b)),in=dot(a,b);
            int q=teken(det);
            eis(q!=0,"vlakke of omkerende hoek in prismaprofiel");
            auto u=kruis(een(a),e),v=kruis(een(b),e);
            R t=det/(norm(a)*norm(b)+in);
            h.push_back({p[i],u,v,(u+v)/(1+dot(u,v)),q,0,atan(t),t});
            L=L+norm(b);
        }
    }
    Index n() const { return h.size(); }
    Index na(Index i) const { return (i+1)%n(); }
    Snede snede(R s,R z,bool rond=true) const {
        Snede uit;
        for (auto& f:h) {
            const R r=f.r+f.q*s;
            const auto o=f.p+z*e;
            if (rond && r>0) {
                P c=o-f.q*f.r*f.m;
                uit.push_back({c+f.q*r*f.u,c+f.q*r*f.v,c,r});
            } else {
                P p=o+s*f.m;
                uit.push_back({p,p,p,0});
            }
        }
        for (Index i=0;i<n();++i)
            eis(dot(uit[na(i)].a-uit[i].b,h[na(i)].p-h[i].p)>0,
                "zijvlak van prisma verdwenen");
        return uit;
    }
    // Elke verstekhoek draagt tan(theta/2) bij aan de kwadratische
    // coëfficiënt. Bij een afronding vervangt de sector de twee driehoeken.
    // A(s)=a+b*s+c*s² en de omtrek is A'(s).
    struct Maten {
        R a,b,c;
        R opp(R s) const { return a+s*(b+s*c); }
        R lengte(R s) const { return b+2*s*c; }
    };
    Maten maten(R s,bool rond=true) const {
        Maten m{A,L,0};
        for (auto& f:h) {
            m.c=m.c+f.t;
            if (rond && f.r+f.q*s>0) {
                R g=f.t-f.half;
                m.a=m.a-g*f.r*f.r;
                m.b=m.b-2*f.q*g*f.r;
                m.c=m.c-g;
            }
        }
        return m;
    }
};
Lus lus(const Snede& v) {
    Lus l;
    for (auto& x:v) {
        if (x.r>0) l.push_back(boog(x.a,x.c));
        l.push_back(x.b);
    }
    return l;
}
// Recht deel tussen twee z-peilen. Bij een wand van een holte keren
// de lussen en de bijdrage aan het volume samen om.
void romp(Model& m,const Profiel& p,R s,R z,R hoogte,int richting=1,bool rond=true) {
    eis(hoogte>0,"prisma zonder rechte hoogte");
    const auto v=p.snede(s,z,rond);
    const auto h=p.e*hoogte;
    for (Index i=0;i<v.size();++i) {
        const auto &x=v[i],&y=v[p.na(i)];
        m.vlak(zin({x.b,y.a,y.a+h,x.b+h},richting));
        if (x.r>0)
            m.cilinder(zin({boog(x.a,x.c),x.b,boog(x.b+h,x.c+h),x.a+h},richting),x.c,p.e,x.r);
    }
    auto a=p.maten(s,rond);
    m.opp=m.opp+hoogte*a.lengte(s);
    m.inhoud=m.inhoud+richting*hoogte*a.opp(s);
}

// Het einde van een gegroeid prisma. Op hoogte u is de vlakke
// verschuiving s=sqrt(d²-u²). In een holle, scherpe hoek snijden
// twee cilinders elkaar op een ellips in het bissectricevlak.
Lus eindband(Model& m,const Profiel& p,R z,int boven,R d,int richting=1) {
    const auto a=p.snede(d,z),b=p.snede(0,z+boven*d);
    const int zinlus=boven*richting;
    auto rand=[&](Index i,bool heen) {
        P o=p.h[i].p+z*p.e;
        P x=heen?a[i].a:b[i].b;
        if (p.h[i].q<0 && p.h[i].r==0) return ellips(x,o);
        return boog(x,heen?b[i].a-boven*d*p.e:b[i].b-boven*d*p.e);
    };
    for (Index i=0;i<p.n();++i) {
        Index j=p.na(i);
        m.cilinder(zin({a[i].b,rand(j,true),b[j].a,rand(i,false)},zinlus),
                    p.h[i].p+z*p.e,p.h[j].p-p.h[i].p,d);
        auto& f=p.h[i];
        if (a[i].r==0 && b[i].r==0) continue;
        eis(f.q>0 || f.r>=d,"torusrand voorbij de as");
        auto o=b[i].c-boven*d*p.e;
        Lus l;
        if (a[i].r>0) l.push_back(boog(a[i].a,a[i].c));
        l.push_back(boog(a[i].b,b[i].b-boven*d*p.e));
        if (b[i].r>0) l.push_back(boog(b[i].b,b[i].c));
        l.push_back(boog(b[i].a,b[i].a-boven*d*p.e));
        if (f.r==0) m.bol(zin(l,zinlus),o,d);
        else m.torus(zin(l,zinlus),o,p.e,f.r,d);
    }
    const auto maat=p.maten(d/2);
    m.inhoud=m.inhoud+richting*d*(maat.a+pi()*d*maat.b/4+2*d*d*maat.c/3);
    m.opp=m.opp+d*(pi()*maat.b/2+2*d*maat.c);
    return zin(lus(b),zinlus);
}

void offset(Model& m,const Profiel& p,R z,R h,R d,bool snij,const Profiel* gat=nullptr,R vloer=0) {
    if (snij || d<0) {
        eis(!gat,"scherpe of krimpende offset met gat");
        romp(m,p,d,z-d,h+2*d,1,!snij);
        for (int k:{-1,1})
            m.vlak(zin(lus(p.snede(d,k<0?z-d:z+h+d,!snij)),k));
        m.opp=m.opp+2*p.maten(d,!snij).opp(d);
        return;
    }
    romp(m,p,d,z,h);
    auto onder=eindband(m,p,z,-1,d);
    auto boven=eindband(m,p,z+h,1,d);
    m.opp=m.opp+2*p.maten(0).opp(0);
    if (!gat) {
        m.vlak(onder);
        m.vlak(boven);
        return;
    }
    // Het gat loopt tegengesteld. Zijn twee banden en rechte mantel
    // trekken dus volume af terwijl de oppervlakte positief blijft.
    const bool door=vloer<=z;
    auto& q=*gat;
    auto hoog=eindband(m,q,z+h,1,d);
    m.vlak(boven,{hoog});
    m.opp=m.opp+q.A;
    if (door) {
        romp(m,q,d,z,h);
        auto laag=eindband(m,q,z,-1,d);
        m.vlak(onder,{laag});
        m.opp=m.opp+q.A;
    } else {
        const R u=vloer+d;
        romp(m,q,d,u,z+h-u);
        m.vlak(onder);
        m.vlak(keer(lus(q.snede(d,u))));
        m.opp=m.opp-q.maten(d).opp(d);
    }
}

// Vlakke projectie van een prisma langs een positieve hoofdas.
struct Basis {
    Pad p,gat;
    int k=2;
    R z,h,vloer;
    P e;
};
bool projecteer(Basis& b,const Ops& ops,Index n) {
    if (!n || n>32) return false;
    auto& a=ops.front();
    if (a.soort!="basis" || a.draai) return false;
    if (n==1 && a.vorm.compare(0,6,"prism_")==0) {
        b.k=a.as;
        b.e=as(b.k);
        b.z=a.hoek[b.k];
        b.vloer=b.z;
        b.h=a.lengte;
        for (auto& v:a.profiel) {
            P p{};
            int j=0;
            for (int i=0;i<3;++i) if (i!=b.k) p[i]=v[j++];
            b.p.push_back(p);
        }
        if (deelopp(b.p,b.e)<0) std::reverse(b.p.begin(),b.p.end());
        return true;
    }
    if (n<2) return false;
    for (Index i=0;i<n;++i) {
        auto& o=ops[i];
        if (o.vorm!="box" || o.draai || (i && o.soort!="plus" && o.soort!="min" && o.soort!="snij")) return false;
    }
    for (int k:{2,1,0}) {
        b.z=a.hoek[k]; b.h=a.maten[k]; b.vloer=b.z;
        bool past=true;
        for (Index i=1;i<n;++i) {
            const auto& o=ops[i];
            if (o.soort=="plus") {
                if (o.hoek[k]!=b.z || o.maten[k]!=b.h) past=false;
            } else {
                if (o.hoek[k]+o.maten[k]<b.z+b.h) past=false;
                if (o.hoek[k]>b.z) {
                    if (o.soort!="min" || n!=2 || o.hoek[k]>=b.z+b.h) past=false;
                    b.vloer=o.hoek[k];
                }
            }
        }
        if (!past) continue;
        auto p=omtrekken(ops,n,k);
        b.e=as(k); b.k=k;
        if (p.size()>2) return false;
        b.p=std::move(p[0]);
        if (p.size()==2) {
            b.gat=std::move(p[1]);
            if (deelopp(b.gat,b.e)>0 || deelopp(b.p,b.e)<0) return false;
        }
        if (b.vloer>b.z && b.gat.empty()) continue;
        return true;
    }
    return false;
}

// Beproef alle aangewezen vlakken, inclusief dubbele punten op één vlak.
bool inwendig(const Basis& b,P x,R marge=0) {
    bool binnen=false;
    const int u=(b.k+1)%3,v=(b.k+2)%3;
    x[b.k]=0;
    for (Index i=0;i<b.p.size();++i) {
        const auto &a=b.p[i],&c=b.p[(i+1)%b.p.size()];
        if (afstand2(x,a,c)<=marge*marge) return false;
        if ((a[v]>x[v])!=(c[v]>x[v]) && x[u]<a[u]+(x[v]-a[v])*(c[u]-a[u])/(c[v]-a[v]))
            binnen=!binnen;
    }
    return binnen;
}
bool bovenopen(const Basis& b,const Op& o,R marge=0) {
    if (o.punten.empty()) return false;
    for (auto& x:o.punten) if (x[b.k]!=b.z+b.h || !inwendig(b,x,marge)) return false;
    return true;
}
Index zijvlak(const Pad& p,P x,int k,R z,R h) {
    if (x[k]<=z || x[k]>=z+h) return p.size();
    x[k]=0;
    for (Index i=0;i<p.size();++i) {
        const P &a=p[i],&c=p[(i+1)%p.size()];
        if (dot(x-a,x-c)<0 && afstand2(x,a,c)==0) return i;
    }
    return p.size();
}
bool alle_zijden(const Basis& b,const Pad& p,const Op& o) {
    std::vector<bool> gezien(p.size());
    for (auto& x:o.punten) {
        auto i=zijvlak(p,x,b.k,b.vloer,b.z+b.h-b.vloer);
        if (i==p.size()) return false;
        gezien[i]=true;
    }
    return std::all_of(gezien.begin(),gezien.end(),[](bool y){return y;});
}

void bak(Model& m,const Basis& b,const Profiel& p,const Op& o) {
    R z=b.z,h=b.h,d=o.d;
    romp(m,p,0,z,h);
    romp(m,p,-d,z+d,h-d,-1,!o.snij);
    m.vlak(keer(lus(p.snede(0,z))));
    m.vlak(lus(p.snede(-d,z+d,!o.snij)));
    m.vlak(lus(p.snede(0,z+h)),{keer(lus(p.snede(-d,z+h,!o.snij)))});
    m.opp=m.opp+2*p.A;
}

bool randkeuze(const Op& o,Index& aantal,const P& a,const P& b) {
    for (Index i=0;i<o.randen.size();++i) {
        auto& r=o.randen[i];
        bool goed=true;
        for (int k=0;k<3;++k)
            if (std::min(a[k],b[k])!=std::min(r[0][k],r[1][k]) ||
                std::max(a[k],b[k])!=std::max(r[0][k],r[1][k])) goed=false;
        if (goed) {
            ++aantal;
            return true;
        }
    }
    return false;
}
bool bolle_ribben(const Basis& b,const Profiel& p,const Op& o) {
    Index gekozen=0;
    for (Index i=0;i<p.n();++i) {
        const auto a=p.h[i].p+b.z*b.e,c=p.h[p.na(i)].p+b.z*b.e,dh=b.h*b.e;
        if (!randkeuze(o,gekozen,a,c) || !randkeuze(o,gekozen,a+dh,c+dh)) return false;
        if (p.h[i].q>0 && !randkeuze(o,gekozen,a,a+dh)) return false;
    }
    return gekozen==o.randen.size();
}

// Opening met een bol. Na erosie blijven de bolle hoeken scherp en
// krijgen de holle hoeken straal d. In de eindbanden keert die straal
// precies terug naar nul, in een punt op een hoorntorus.
Profiel kernprofiel(const Profiel& p,R d) {
    Pad v;
    for (auto& f:p.h) v.push_back(f.p-d*f.m);
    Profiel q(v,p.e);
    for (Index i=0;i<p.n();++i) q.h[i].r=std::max(R(0),p.h[i].r-p.h[i].q*d);
    return q;
}

// Lossing van alle zijden van een recht profiel. Bij een samenvallende
// drager wordt iedere rechte ribbe eerst in dezelfde deelstukken geknipt.
// Tegenlopende stukken verdwijnen paarsgewijs boven de sluitingshoogte.
struct Segment { P a,b; };
Pad splits(const Pad& p,Index i) {
    auto a=p[i],b=p[(i+1)%p.size()];
    Pad q{a};
    for (auto& x:p) if (dot(x-a,x-b)<0 && afstand2(x,a,b)==0) q.push_back(x);
    std::stable_sort(q.begin(),q.end(),[&](auto& l,auto& r){ return dot(l-r,b-a)<0; });
    q.erase(std::unique(q.begin(),q.end()),q.end());
    return q;
}
Pad restprofiel(const Pad& p) {
    std::vector<Segment> delen;
    for (Index i=0;i<p.size();++i) {
        auto q=splits(p,i);
        q.push_back(p[(i+1)%p.size()]);
        for (Index j=1;j<q.size();++j) {
            if (q[j-1]==q[j]) continue;
            auto it=std::find_if(delen.begin(),delen.end(),[&](auto& s){return s.b==q[j-1] && s.a==q[j];});
            if (it==delen.end()) delen.push_back({q[j-1],q[j]});
            else delen.erase(it);
        }
    }
    Pad uit;
    if (delen.empty()) return uit;
    P x=delen.front().a;
    while (!delen.empty()) {
        auto it=std::find_if(delen.begin(),delen.end(),[&](auto& s){return s.a==x;});
        eis(it!=delen.end() && std::count_if(delen.begin(),delen.end(),[&](auto& s){return s.a==x;})==1,
            "lossing splitst in meer dan een profiel");
        uit.push_back(x);
        x=it->b;
        delen.erase(it);
    }
    eis(x==uit.front(),"open restprofiel bij lossing");
    return uit;
}

// Bovengrens voor de verplaatsing van alle hoekpunten per eenheid
// normaalverplaatsing. Door interpolatie geldt ze op de hele ribbe.
R marge_verstek(const Pad& verplaatsing,R d) {
    R factor=1;
    for (auto& v:verplaatsing) {
        while (dot(v,v)>factor*factor) {
            eis(factor<1048576,"te spits verstek in prismaprofiel");
            factor=2*factor;
        }
    }
    return factor*d;
}

// Lossing van afzonderlijke rechte wanden, ook bij scheve hoeken in
// het grondvlak. De topologie moet op het hele interval gelijk blijven.
void prismalossing(Model& m,const Basis& b,const Profiel& p,const Op& o) {
    const P e=b.e;
    int zin=teken(o.richting[b.k]);
    eis(zin && o.richting==e*o.richting[b.k],"trekrichting verschilt van de prisma-as");
    std::vector<int> keuze(p.n());
    for (auto& x:o.punten) {
        auto i=zijvlak(b.p,x,b.k,b.z,b.h);
        eis(i<p.n(),"punt buiten het zijvlak van het prisma");
        keuze[i]=1;
    }
    Pad v;
    for (Index i=0;i<p.n();++i) {
        auto& f=p.h[i];
        int a=keuze[(i+p.n()-1)%p.n()],c=keuze[i];
        R t=dot(f.u,f.v);
        // De twee vergelijkingen voor elk nieuw hoekpunt zijn
        // u·v_i = a en v·v_i = c in het vlak van het profiel.
        v.push_back(((a-c*t)*f.u+(c-a*t)*f.v)/(1-t*t));
    }
    auto h=o.hoekgraden;
    R t=abs(h)==45?R(teken(h)):tan(h*pi()/180);
    auto z0=b.z,z1=b.z+b.h,n=o.neutraal[b.k];
    auto afstand=[&](R z) {
        R u=zin*(z-n);
        return o.scheiding && u<0?R(0):(-u*t);
    };
    R d=abs(t)*std::max(abs(z0-n),abs(z1-n));
    ruimte(b.p,e,marge_verstek(v,d),false);
    auto rij=[&](R z) {
        Pad q;
        for (Index i=0;i<p.n();++i) q.push_back(b.p[i]+e*z+v[i]*afstand(z));
        for (Index i=0;i<p.n();++i) {
            auto j=p.na(i);
            eis(dot(q[j]-q[i],b.p[j]-b.p[i])>0,"lossing bereikt een buurwand");
        }
        return q;
    };
    auto laag=rij(z0);
    m.vlak(keer(veelhoek(laag)));
    m.opp=m.opp+deelopp(laag,e);
    auto band=[&](R tot) {
        Pad hoog=rij(tot),midden;
        for (Index i=0;i<p.n();++i) {
            auto j=p.na(i);
            m.vlak({laag[i],laag[j],hoog[j],hoog[i]});
            midden.push_back((laag[i]+hoog[i])/2);
            P basis=laag[j]-laag[i]+hoog[j]-hoog[i];
            m.opp=m.opp+norm(kruis(basis,hoog[i]-laag[i]))/2;
        }
        // De doorsnede varieert kwadratisch. Simpson is hier exact.
        m.inhoud=m.inhoud+(tot-z0)*(deelopp(laag,e)+4*deelopp(midden,e)+deelopp(hoog,e))/6;
        laag=std::move(hoog);
        z0=tot;
    };
    if (o.scheiding && n>z0 && n<z1) band(n);
    band(z1);
    m.vlak(veelhoek(laag));
    m.opp=m.opp+deelopp(laag,e);
}
void lossing(Model& m,const Basis& b,const Op& o) {
    const bool gat=!b.gat.empty();
    R z=b.vloer,eind=b.z+b.h;
    const P e=b.e;
    R hoek=o.hoekgraden;
    eis(hoek>0 && hoek<90 && o.neutraal[b.k]==z && !o.scheiding &&
        o.richting[b.k]>0 && o.richting==e*o.richting[b.k],
        "lossing op prisma vraagt neutraal vlak op bodem en positieve as");
    Pad v=gat?b.gat:b.p;
    eis(alle_zijden(b,v,o),"niet alle zijden voor lossing gekozen");
    if (gat) {
        eis(z>b.z,"lossing van doorlopend gat");
        Profiel buiten(b.p,e);
        romp(m,buiten,0,b.z,b.h);
        m.vlak(keer(lus(buiten.snede(0,b.z))));
        m.opp=m.opp+2*buiten.A;
    }
    const R t=hoek==45?R(1):tan(hoek*pi()/180);
    const R rek=wortel(1+t*t);
    auto kap=[&](const Pad& pad,R peil) {
        Lus l;
        for (auto& x:pad) l.push_back(x+peil*e);
        return l;
    };
    m.vlak(keer(kap(v,z)));
    m.opp=m.opp+abs(deelopp(v,e));
    for (int stap=0;stap<16;++stap) {
        Profiel p(v,e);
        R d=t*(eind-z);
        bool slot=true;
        for (auto& a:p.h) for (auto& c:p.h) {
            if (dot(a.v,c.v)!=-1) continue;
            R stop=dot(a.v,a.p-c.p)/2;
            if (stop>0 && stop<=d) { d=stop; slot=false; }
        }
        // Tot de eerstvolgende tegemoetkomende rechte kan er geen
        // wisseling in de volgorde van de x- of y-dragers zijn.
        const R h=d/t;
        auto maat=p.maten(0,false);
        m.inhoud=m.inhoud+h*(maat.a-d*maat.b/2+maat.c*d*d/3);
        m.opp=m.opp+rek*h*(maat.b-maat.c*d);
        Pad q;
        for (auto& f:p.h) q.push_back(f.p-d*f.m);
        if (gat) {
            for (auto& x:q) eis(inwendig(b,x),"lossing raakt buitenwand");
            eis(b.p.size()==4 && v.size()==4,"lossing van niet-rechthoekige zak");
        }
        for (Index i=0;i<p.n();++i) {
            Index j=p.na(i);
            Lus l{v[i]+z*e,v[j]+z*e};
            if (slot) l.push_back(q[j]+(z+h)*e);
            else {
                auto rij=splits(q,i);
                rij.push_back(q[j]);
                if (rij.front()!=rij.back()) rij.erase(rij.begin());
                else rij.pop_back();
                for (auto it=rij.rbegin();it!=rij.rend();++it) l.push_back(*it+(z+h)*e);
            }
            if (slot || q[i]!=q[j]) l.push_back(q[i]+(z+h)*e);
            m.vlak(std::move(l));
        }
        if (slot) {
            if (gat) m.vlak(kap(b.p,eind),{kap(q,eind)});
            else m.vlak(kap(q,eind));
            m.opp=m.opp+deelopp(q,e);
            return;
        }
        v=restprofiel(q);
        if (v.empty()) return;
        z=z+h;
        if (z==eind) {
            m.vlak(kap(v,z));
            m.opp=m.opp+deelopp(v,e);
            return;
        }
    }
    throw NietOndersteund("te veel opeenvolgende sluitingen bij lossing");
}

// Een opening in de stap van een L beslaat alleen de gemeenschappelijke
// rechthoek van beide zijwanden. De gekrompen en gegroeide profielen
// hebben hun eindpunten in het openingsvlak onderling verschoven.
bool stapwand(Model& m,const Basis& b,const Profiel& p,const Op& o) {
    if (!o.snij || o.punten.empty()) return false;
    Index i=zijvlak(b.p,o.punten.front(),b.k,b.z,b.h);
    if (i==p.n()) return false;
    for (auto& x:o.punten) if (zijvlak(b.p,x,b.k,b.z,b.h)!=i) return false;
    Index j=p.na(i);
    if (p.h[i].q==p.h[j].q) return false;
    bool buiten=o.zijde=="buiten";
    auto d=o.d;
    auto zet=[&](R s) {
        Pad v;
        for (Index a=0;a<p.n();++a) {
            P x=p.h[a].p+s*p.h[a].m;
            if (a==i || a==j) x=x-s*p.h[i].v;
            v.push_back(x);
        }
        return v;
    };
    auto X=zet(buiten?d:R(0)),Y=zet(buiten?R(0):-d);
    auto z=b.z-(buiten?d:R(0)),h=b.h+(buiten?2*d:R(0));
    eis(h>2*d,"stapschil zonder binnenruimte");
    auto e=b.e;
    int k=dot(X[j]-X[i],Y[j]-X[j])>0?1:-1;
    if (k<0) std::swap(i,j);
    auto A=X[i]+z*e,B=X[j]+z*e,C=Y[i]+z*e,D=Y[j]+z*e;
    P H=h*e,F=d*e,G=H-F;
    eis(dot(B-A,B-C)>0,"stapopening verdwenen");
    m.vlak(zin({A,B,B+F,C+F,C+G,B+G,B+H,A+H},k));
    m.vlak(zin({B+F,D+F,D+G,B+G},-k));
    m.opp=m.opp-2*norm(B-C)*(h-2*d);
    int s=1;
    for (auto v:{X,Y}) {
        R t=s>0?R(0):d;
        const auto laag=e*(z+t),hoog=e*(z+h-t);
        Lus l,r;
        R omtrek;
        for (Index a=0;a<p.n();++a) {
            auto c=p.na(a);
            omtrek=omtrek+norm(v[c]-v[a]);
            l.push_back(v[a]+laag);
            r.push_back(v[a]+hoog);
            if ((a==i && c==j) || (a==j && c==i)) {
                if (s<0) { l.push_back(B+F); r.push_back(B+G); }
                continue;
            }
            Lus wand{v[a]+laag,v[c]+laag};
            if (s>0 && c==j) { wand.push_back(B+F); wand.push_back(B+G); }
            wand.push_back(v[c]+hoog);
            wand.push_back(v[a]+hoog);
            if (s>0 && a==j) { wand.push_back(B+G); wand.push_back(B+F); }
            m.vlak(zin(wand,s));
        }
        m.vlak(zin(l,-s));
        m.vlak(zin(r,s));
        R opp=deelopp(v,e);
        m.opp=m.opp+2*opp+omtrek*(h-2*t);
        m.inhoud=m.inhoud+s*opp*(h-2*t);
        s=-1;
    }
    return true;
}

bool kapkeuze(const Profiel& p,const Op& o,R z) {
    auto s=p.snede(0,z);
    Index t=0;
    for (Index i=0;i<s.size();++i) {
        if (!randkeuze(o,t,s[i].b,s[p.na(i)].a)) return false;
        if (s[i].r>0 && !randkeuze(o,t,s[i].a,s[i].b)) return false;
    }
    return t==o.randen.size();
}

// Rechte, lineaire overgang tussen twee parallelle profielen. De boog
// in een holle hoek neemt in straal toe naar de afgeschuinde kap.
Lus schuine_band(Model& m,const Profiel& p,R z,int k,R d) {
    const auto a=p.snede(0,z),b=p.snede(-d,z+k*d);
    for (Index i=0;i<p.n();++i) {
        auto j=p.na(i);
        m.vlak(zin({a[i].b,a[j].a,b[j].a,b[i].b},k));
        m.kegel(zin({boog(a[i].a,a[i].c),a[i].b,boog(b[i].b,b[i].c),b[i].a},k),
                a[i].c,-k*p.h[i].q*p.e,a[i].r,pi()/4);
    }
    const auto maat=p.maten(0);
    m.inhoud=m.inhoud+d*(maat.a-maat.b*d/2+maat.c*d*d/3);
    m.opp=m.opp+wortel(2)*d*(maat.b-d*maat.c);
    return zin(lus(b),k);
}

bool blad(Model& m,const Ops& ops) {
    bool open=ops.back().soort=="schil";
    if (ops.size()<Index(open?4:3)) return false;
    Index n=ops.size()-(open?3:2);
    const Op &eerste=ops[n],&tweede=ops[n+1],&o=ops.back();
    bool schuin=tweede.soort=="afschuin";
    if (eerste.soort!="afrond" || !eerste.verloop.empty() || !tweede.verloop.empty() ||
        (schuin?(open || tweede.met_hoek || tweede.d!=tweede.d2):tweede.soort!="afrond")) return false;
    const R r=eerste.d,d=tweede.d;
    if (d>=r || (open && (o.zijde!="binnen" || o.snij || o.d>=d))) return false;
    Basis b;
    if (n==1 && ops[0].vorm=="box" && !ops[0].draai) {
        b.p=omtrekken(ops,1,2).front(); b.e=as(2); b.z=ops[0].hoek[2]; b.h=ops[0].maten[2];
    } else if (ops[0].vorm!="box" || !projecteer(b,ops,n) || !b.gat.empty()) return false;
    Profiel p(b.p,b.e);
    Index t=0;
    for (auto& f:p.h) {
        if (!randkeuze(eerste,t,f.p+b.z*b.e,f.p+(b.z+b.h)*b.e)) return false;
        f.r=r;
    }
    if (t!=eerste.randen.size()) return false;
    ruimte(b.p,b.e,r,true);
    int k=kapkeuze(p,tweede,b.z)?-1:kapkeuze(p,tweede,b.z+b.h)?1:0;
    if (!k || (open && (k>0 || !bovenopen(b,o,r)))) return false;
    auto q=kernprofiel(p,d);
    const R z=b.z+(k>0?b.h-d:d),z0=b.z+(k>0?R(0):d),eind=b.z+(k>0?R(0):b.h);
    romp(m,p,0,z0,b.h-d);
    auto sluit=schuin?schuine_band(m,p,z,k,d):eindband(m,q,z,k,d);
    m.vlak(sluit);
    m.opp=m.opp+q.maten(0).opp(0);
    auto vrij=zin(lus(p.snede(0,eind)),-k);
    m.opp=m.opp+p.maten(0).opp(0);
    if (open) {
        romp(m,p,-o.d,z0,b.h-d,-1);
        auto bodem=eindband(m,q,z,k,d-o.d,-1);
        m.vlak(bodem);
        m.vlak(vrij,{keer(lus(p.snede(-o.d,eind)))});
        m.opp=m.opp+q.maten(0).opp(0)-p.maten(-o.d).opp(-o.d);
    } else m.vlak(vrij);
    return true;
}

// Min-dozen vormen een zak. Controleer per hoek of de vierkante
// correctie en de snijcilinder samen exact een kwartboog leveren.
bool afgeronde_zak(Model& m,const Ops& ops) {
    if (ops.size()<5 || ops.front().vorm!="box" || ops.front().draai ||
        ops.back().soort!="afrond" || !ops.back().verloop.empty()) return false;
    auto& blok=ops.front();
    auto& o=ops.back();
    R z=blok.hoek[2]+blok.maten[2],vloer=ops[1].hoek[2],d=o.d;
    if (vloer<=blok.hoek[2] || z-vloer<=d) return false;
    Ops snede;
    Index i=1;
    for (;i+1<ops.size();++i) {
        auto& a=ops[i];
        if (a.vorm!="box" || a.soort!="min" || a.draai || ops[i+1].vorm=="cyl") break;
        if (a.hoek[2]!=vloer || a.hoek[2]+a.maten[2]<z) return false;
        for (int k:{0,1}) if (a.hoek[k]<=blok.hoek[k] ||
            a.hoek[k]+a.maten[k]>=blok.hoek[k]+blok.maten[k]) return false;
        snede.push_back(a);
        snede.back().soort="plus";
    }
    if (snede.empty() || snede.size()>16 || i+1>=ops.size() || ops[i+1].vorm!="cyl") return false;
    auto l=omtrekken(snede,snede.size(),2);
    if (l.size()!=1 || i+2*l.front().size()+1!=ops.size()) return false;
    auto e=as(2);
    Profiel p(l.front(),e);
    R maxr=0;
    for (;i+1<ops.size();i+=2) {
        const auto &a=ops[i],&c=ops[i+1];
        R r=c.straal;
        if (a.vorm!="box" || a.draai || c.vorm!="cyl" || c.draai || c.as!=2 ||
            a.maten[0]!=r || a.maten[1]!=r || a.hoek[2]!=vloer || c.hoek[2]!=vloer ||
            c.lengte<z-vloer || a.maten[2]<z-vloer ||
            (a.soort=="plus" && a.maten[2]!=z-vloer) || (c.soort=="plus" && c.lengte!=z-vloer)) return false;
        int q=a.soort=="plus"?1:-1;
        if ((q>0 && c.soort!="min") || (q<0 && (a.soort!="min" || c.soort!="plus"))) return false;
        P hoek=c.hoek-vloer*e;
        auto it=std::find_if(p.h.begin(),p.h.end(),[&](auto& f){
            if (f.q!=q || f.r!=0 || f.p-q*r*f.m!=hoek) return false;
            for (int k:{0,1}) if (std::min(f.p[k],hoek[k])!=a.hoek[k]) return false;
            return true;
        });
        if (it==p.h.end() || (q>0 && r<d)) return false;
        it->r=r;
        maxr=std::max(maxr,r);
    }
    ruimte(l.front(),e,maxr,true);
    if (!kapkeuze(p,o,vloer)) return false;
    Profiel buiten(omtrekken(ops,1,2).front(),e);
    romp(m,buiten,0,blok.hoek[2],blok.maten[2]);
    m.vlak(keer(lus(buiten.snede(0,blok.hoek[2]))));
    m.vlak(lus(buiten.snede(0,z)),{keer(lus(p.snede(0,z)))});
    romp(m,p,0,vloer+d,z-vloer-d,-1);
    auto kern=kernprofiel(p,d);
    m.vlak(eindband(m,kern,vloer+d,-1,d,-1));
    m.opp=m.opp+2*buiten.A-p.maten(0).opp(0)+kern.maten(0).opp(0);
    return true;
}

// Een afronding langs de as vervangt het snijpunt van twee steunlijnen
// door een cirkelboog. Alleen het open deel tussen de raakpunten telt.
void verwijder_bogen(Profiel& p,const Basis& b,const Op& rand,const Op& keuze) {
    Index aantal=0;
    R marge;
    for (auto& f:p.h) if (randkeuze(rand,aantal,f.p+b.z*b.e,f.p+(b.z+b.h)*b.e)) {
        f.r=rand.d;
        marge=std::max(marge,f.r*abs(f.t)); // afstand van hoek tot raakpunt
    }
    eis(aantal && aantal==rand.randen.size(),"onbekende langsrand van prisma");
    ruimte(b.p,b.e,marge,false);
    auto v=p.snede(0,0);
    for (auto x:keuze.punten) {
        eis(x[b.k]>b.z && x[b.k]<b.z+b.h,"keuze buiten de hoogte van het prisma");
        x[b.k]=0;
        Index gevonden=p.n();
        for (Index i=0;i<p.n();++i) if (v[i].r>0) {
            const auto& k=v[i];
            P w=x-k.c;
            if (dot(w,w)==k.r*k.r && p.h[i].q*dot(b.e,kruis(k.a-k.c,w))>0 &&
                p.h[i].q*dot(b.e,kruis(w,k.b-k.c))>0) {
                eis(gevonden==p.n(),"meerduidige keuze van prisma-afronding");
                gevonden=i;
            }
        }
        eis(gevonden<p.n() && p.h[gevonden].r>0,"onbekende of dubbele prisma-afronding");
        p.h[gevonden].r=0;
    }
}

// De eindpunten bewegen lineair en de richting van een zijde blijft
// gelijk. Blijven beide uiteinden van de andere zijde aan dezelfde kant
// van die drager, dan is er ook onderweg geen kruising.
void vrij_bij_schuiven(const Pad& p,const Pad& q,const P& e) {
    const auto n=p.size();
    auto gescheiden=[&](Index i,Index j) {
        P normaal=kruis(p[(i+1)%n]-p[i],e);
        int zin=teken(dot(normaal,p[j]-p[i]));
        for (auto k:{j,(j+1)%n})
            if (zin*dot(normaal,p[k]-p[i])<=0 || zin*dot(normaal,q[k]-q[i])<=0) return false;
        return true;
    };
    for (Index i=0;i<n;++i) for (Index j=i+2;j<n;++j) {
        if (!i && j+1==n) continue;
        eis(gescheiden(i,j) || gescheiden(j,i),"mogelijke kruising bij verplaatsen van prismawand");
    }
}

Profiel wijzig_wanden(const Basis& b,const Profiel& p,const Op& o) {
    std::vector<bool> gekozen(p.n());
    for (auto& x:o.punten) {
        auto i=zijvlak(b.p,x,b.k,b.z,b.h);
        eis(i<p.n() && !gekozen[i],"onbekende of dubbele prismawand");
        gekozen[i]=true;
    }
    const bool wis=o.soort=="verwijder";
    // Aan weerszijden van een inkeping kan hetzelfde vlak doorlopen.
    // De twee stukken moeten in dezelfde zin en volgorde liggen.
    auto doorlopend=[&](const Segment& a,const Segment& c) {
        P u=a.b-a.a,v=c.b-c.a;
        return dot(u,v)>0 && dot(u,c.a-a.b)>0 &&
               dot(b.e,kruis(u,v))==0 && dot(b.e,kruis(u,c.a-a.b))==0;
    };
    std::vector<Segment> lijnen;
    for (Index i=0;i<p.n();++i) {
        P d{};
        if (gekozen[i]) {
            if (wis) continue;
            d=o.soort=="verschuif"?o.d*p.h[i].v:o.schuif;
            d[b.k]=0;
        }
        Segment lijn{b.p[i]+d,b.p[p.na(i)]+d};
        if (wis && !lijnen.empty() && doorlopend(lijnen.back(),lijn)) lijnen.back().b=lijn.b;
        else lijnen.push_back(lijn);
    }
    if (wis && lijnen.size()>1 && doorlopend(lijnen.back(),lijnen.front())) {
        lijnen.front().a=lijnen.back().a;
        lijnen.pop_back();
    }
    const Index n=lijnen.size();
    eis(n>=3,"te weinig overblijvende prismawanden");
    Pad q;
    for (Index i=0;i<n;++i) {
        const auto &a=lijnen[(i+n-1)%n],&c=lijnen[i];
        const P u=a.b-a.a,v=c.b-c.a;
        R det=dot(b.e,kruis(u,v));
        eis(det!=0,"evenwijdige dragers naast verwijderde prismawanden");
        const P x=a.a+u*(dot(b.e,kruis(c.a-a.a,v))/det);
        if (wis) eis(dot(x-a.b,u)>=0 && dot(x-c.a,v)<=0,"prismawanden sluiten niet door verlenging");
        q.push_back(x);
    }
    for (Index i=0;i<n;++i)
        eis(dot(q[(i+1)%n]-q[i],lijnen[i].b-lijnen[i].a)>0,"prismawand verdwenen of omgekeerd");
    if (wis) ruimte(q,b.e,0,false);
    else vrij_bij_schuiven(b.p,q,b.e);
    eis(deelopp(q,b.e)>0,"omgekeerde prismaomtrek");
    return Profiel(q,b.e);
}
}

bool editprofiel9(const Ops& ops,Model& m) {
    if (ops.size()<2 || ops.size()>3 || ops.front().vorm.compare(0,6,"prism_")!=0) return false;
    const auto& o=ops.back();
    if (o.soort!="verwijder" && o.soort!="verplaats" && o.soort!="verschuif") return false;
    Basis b;
    if (!projecteer(b,ops,1)) return false;
    eis(!o.punten.empty(),"geen prismawanden gekozen");
    Profiel p(b.p,b.e);
    if (ops.size()==3) {
        if (ops[1].soort!="afrond" || !ops[1].verloop.empty() || o.soort!="verwijder") return false;
        verwijder_bogen(p,b,ops[1],o);
    } else {
        ruimte(b.p,b.e,0,false);
        p=wijzig_wanden(b,p,o);
    }
    romp(m,p,0,b.z,b.h);
    m.vlak(keer(lus(p.snede(0,b.z))));
    m.vlak(lus(p.snede(0,b.z+b.h)));
    m.opp=m.opp+2*p.maten(0).opp(0);
    return true;
}

bool prisma9(const Ops& ops,Model& m) {
    if (ops.size()<2) return false;
    if (blad(m,ops) || afgeronde_zak(m,ops)) return true;
    auto& o=ops.back();
    const auto n=ops.size()-1;
    const bool open=o.soort=="schil",rond=o.soort=="afrond",draft=o.soort=="lossing";
    if (!(open || rond || draft || o.soort=="offset")) return false;
    Basis b;
    if (!projecteer(b,ops,n)) return false;
    Profiel p(b.p,b.e);
    bool dozen=ops.front().vorm=="box";
    if (!dozen && rond) return false;
    if (draft) {
        if (!dozen) prismalossing(m,b,p,o);
        else if (n==2) lossing(m,b,o);
        else return false;
        return true;
    }
    const R d=abs(o.d);
    if (d==0) return false;
    if (rond) {
        if (!b.gat.empty() || !o.verloop.empty() || !bolle_ribben(b,p,o)) return false;
        ruimte(b.p,b.e,d,true);
        offset(m,kernprofiel(p,d),b.z+d,b.h-2*d,d,false);
        return true;
    }
    if (!dozen && o.snij) {
        if (std::all_of(p.h.begin(),p.h.end(),[](auto& f){return f.q>0;})) return false;
        Pad v;
        for (auto& f:p.h) v.push_back(f.m);
        ruimte(b.p,b.e,marge_verstek(v,d),false);
    } else ruimte(b.p,b.e,d,dozen);
    if (open) {
        if (!b.gat.empty()) return false;
        if (dozen && stapwand(m,b,p,o)) return true;
        if (o.zijde!="binnen" || !bovenopen(b,o)) return false;
        bak(m,b,p,o);
        return true;
    }
    if (b.gat.empty()) offset(m,p,b.z,b.h,o.d,o.snij);
    else {
        if (n!=2 || b.p.size()!=4 || b.gat.size()!=4) return false;
        ruimte(b.gat,b.e,d,true);
        Profiel gat(b.gat,b.e);
        offset(m,p,b.z,b.h,o.d,o.snij,&gat,b.vloer);
    }
    return true;
}
}
