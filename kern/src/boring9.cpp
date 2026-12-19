// Boringen, kamers, groeven en ronde wanden in het lusmodel, met inhoud en oppervlakte.
#include "model9.h"

namespace wkern::bew {
namespace {

R kw(const R& x) { return x*x; }
P op(P p,int k,R z) { p[k]=z; return p; }
P straal(int i,int k=2) {
    const int j=i%4;
    auto v=as((k+1+j%2)%3);
    return j<2 ? v : -v;
}
P plat(P p) { return op(p,2,0); }
R afstand2(P p,P c) { auto v=plat(p-c); return dot(v,v); }

// Alleen de aanduidingen mogen afgerond zijn. Tegenover elkaar
// liggende vlakken en afstanden van het model worden exact getoetst.
bool op_mantel(P p,P c,R r,R a,R b) {
    return a<p[2] && p[2]<b && abs(afstand2(p,c)-r*r)<r*r/500000000;
}
bool gekozen(const Op& o,P p,P q) {
    R marge2=dot(p-q,p-q)/kw(R(1000000000));
    bool gevonden=false;
    for (const auto& paar:o.randen) {
        bool goed=true;
        for (int i=0;i<3;++i) {
            R a=paar[0][i],b=paar[1][i];
            if ((kw(p[i]-a)>=marge2 || kw(q[i]-b)>=marge2) &&
                (kw(p[i]-b)>=marge2 || kw(q[i]-a)>=marge2)) { goed=false; break; }
        }
        if (goed && gevonden) return false;
        gevonden=gevonden || goed;
    }
    return gevonden;
}
bool ringkeuze(const Op& o,P c,R r) {
    P v={r,r,0};
    return gekozen(o,c-v,c+v);
}

Lus cirkel(P c,R r,int k=2) {
    Lus l;
    for (int i=0;i<4;++i) l.push_back(boog(c+straal(i,k)*r,c));
    return l;
}
Lus rechthoek(P a,P b,R z) {
    return {op(a,2,z),P{b[0],a[1],z},op(b,2,z),P{a[0],b[1],z}};
}
void wanden(Model& m,P a,P b,bool binnen=false) {
    auto l=rechthoek(a,b,a[2]);
    for (int i=0;i<4;++i) {
        auto p=l[i].p,q=l[(i+1)%4].p;
        Lus rand={p,q,op(q,2,b[2]),op(p,2,b[2])};
        m.vlak(binnen?keer(rand):rand);
    }
}
void blok(Model& m,P a,P b,std::vector<Lus> onder={},std::vector<Lus> boven={}) {
    auto d=b-a;
    wanden(m,a,b);
    m.vlak(keer(rechthoek(a,b,a[2])),onder);
    m.vlak(rechthoek(a,b,b[2]),boven);
    m.inhoud=m.inhoud+d[0]*d[1]*d[2];
    m.opp=m.opp+2*(d[0]*d[1]+d[1]*d[2]+d[2]*d[0]);
}
bool past(P a,P b,P c,R r) {
    for (int k:{0,1}) if (c[k]-r<=a[k] || c[k]+r>=b[k]) return false;
    return true;
}

// Voor een gericht meridiaanstuk van (r,z) naar (s,w) is de positieve
// normaal (dw,-dr). De twee grootheden zijn π∫ρ² dz en 2π∫ρ ds.
// De vlakke deksels tellen alleen voor de oppervlakte mee.
struct Omloop {
    Model& m;
    P asplek;
    int k=2;
    P centrum(R z) const { return op(asplek,k,z); }
    Lus ring(R r,R z) const { return cirkel(centrum(z),r,k); }
    void recht(R r,R z,R s,R w,int aantal=4) const {
        P a=centrum(z),b=centrum(w);
        const R h=w-z;
        if (h==0 && s==r) return;
        const int groei=teken(s-r);
        for (int i=0;i<aantal;++i) {
            auto v=straal(i,k),u=straal(i+1,k);
            Lus l={boog(a+r*v,a),a+r*u,boog(b+s*u,b),b+s*v};
            if (!groei) m.cilinder(l,a,as(k),r);
            else m.kegel(l,a,as(k)*(groei*teken(h)),r,atan(abs((s-r)/h)));
        }
        m.inhoud=m.inhoud+pi()*aantal*h*(kw(r)+r*s+kw(s))/12;
        m.opp=m.opp+pi()*aantal*(r+s)*wortel(kw(h)+kw(s-r))/4;
    }
    // R en d zijn de grote en kleine straal. Begin en eind van de
    // profielboog liggen in dezelfde halve cirkel, |hoek| < π.
    void rond(R groot,R d,R peil,R r,R z,R s,R w,R hoek,int aantal=4) const {
        P c=centrum(peil),a=centrum(z),b=centrum(w);
        for (int i=0;i<aantal;++i) {
            P v=straal(i,k),u=straal(i+1,k);
            Lus l;
            if (r>0) l.push_back(boog(a+r*v,a));
            l.push_back(boog(a+r*u,c+groot*u));
            if (s>0) l.push_back(boog(b+s*u,b));
            l.push_back(boog(b+s*v,c+groot*v));
            m.torus(l,c,as(k),groot,d);
        }
        const R y=z-peil,v=w-peil;
        // ρ = R + d cos(t), z = peil + d sin(t).
        m.inhoud=m.inhoud+pi()*aantal*((kw(groot)+kw(d))*(v-y)+
            groot*(kw(d)*hoek+v*(s-groot)-y*(r-groot))-(v*v*v-y*y*y)/3)/4;
        m.opp=m.opp+pi()*aantal*d*abs(groot*hoek+v-y)/2;
    }
};

// Schuif de boorrand langs de cirkel totdat de as of het verhoogde
// bodemvlak wordt bereikt. Beslis de volgorde vóór het worteltrekken.
void groeigat(const Omloop& o,R r,R d,R onder,R boven,bool door) {
    auto& m=o.m;
    const R p=door?R(0):std::max(R(0),d-(boven-onder));
    const bool dicht=kw(r)+kw(p)<=kw(d);
    const R u=dicht?r:wortel(kw(d)-kw(p));
    const R q=dicht?wortel(kw(d)-kw(r)):p;
    const R s=dicht?R(0):r-u;
    const R hoek=q==0?pi()/2:atan(u/q);
    o.rond(r,d,boven,r,boven+d,s,boven+q,hoek);
    m.opp=m.opp-pi()*r*r;
    if (door) {
        o.rond(r,d,onder,s,onder-q,r,onder-d,hoek);
        m.opp=m.opp-pi()*r*r;
    }
    if (dicht) return;
    if (!door) {
        m.vlak(o.ring(s,onder+d));
        m.opp=m.opp+pi()*s*s;
    }
    if (door || boven>onder+d) o.recht(s,boven,s,door?onder:onder+d);
}

// Alle twaalf ribben van de doos a..b, elk precies eens gekozen.
bool alle_twaalf(P a,P b,const Op& o) {
    if (o.randen.size()!=12) return false;
    std::vector<std::array<int,4>> gezien;
    for (const auto& e:o.randen) {
        int as=-1; std::array<int,4> sleutel{};
        for (int k=0;k<3;++k) {
            const bool p0=e[0][k]==a[k]||e[0][k]==b[k], p1=e[1][k]==a[k]||e[1][k]==b[k];
            if (!p0 || !p1) return false;
            if (e[0][k]!=e[1][k]) { if (as>=0) return false; as=k; }
            else sleutel[1+k]=e[0][k]==b[k];
        }
        if (as<0) return false;
        sleutel[0]=as; sleutel[1+as]=0;
        for (const auto& x:gezien) if (x==sleutel) return false;
        gezien.push_back(sleutel);
    }
    return true;
}

bool groei(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    if (o.soort!="offset" || o.d<=0 || o.snij) return false;
    const P a=ops.front().hoek,b=a+ops.front().maten;
    // Een doos met alle ribben afgerond (straal s) is haar kern a+s..b−s gegroeid met s; de boringen
    // liggen binnen het vlakke deel van het bovenvlak, dus hun groei hangt alleen van de groei zelf af.
    std::size_t eerste=1;
    P ka=a,kb=b;
    R s=0;
    if (ops.size()>3 && ops[1].soort=="afrond") {
        const auto& f=ops[1];
        if (!f.verloop.empty() || !(f.d>0) || !alle_twaalf(a,b,f)) return false;
        s=f.d;
        for (int k=0;k<3;++k) { ka[k]=a[k]+s; kb[k]=b[k]-s; if (!(ka[k]<kb[k])) return false; }
        eerste=2;
    }
    std::vector<Lus> onder,boven;
    for (std::size_t j=eerste;j+1<ops.size();++j) {
        const auto& g=ops[j];
        if (g.soort!="min" || g.vorm!="cyl" || g.as!=2 ||
            !past(ka,kb,g.hoek,g.straal) || g.hoek[2]>=b[2] || g.hoek[2]+g.lengte<b[2]) return false;
        for (std::size_t k=eerste;k<j;++k)
            if (afstand2(g.hoek,ops[k].hoek)<=kw(g.straal+ops[k].straal)) return false;
    }
    for (std::size_t j=eerste;j+1<ops.size();++j) {
        const auto& g=ops[j];
        const bool door=g.hoek[2]<=a[2];
        const Omloop gat{m,g.hoek};
        if (door) onder.push_back(gat.ring(g.straal,a[2]-o.d));
        boven.push_back(keer(gat.ring(g.straal,b[2]+o.d)));
        groeigat(gat,g.straal,o.d,std::max(a[2],g.hoek[2]),b[2],door);
    }
    groeidoos(m,ka,kb,s+o.d,onder,boven);
    return true;
}

bool plaat(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    if (o.soort!="verdik" || o.punten.empty()) return false;
    const P a=ops.front().hoek,b=a+ops.front().maten;
    const R z=o.punten[0][2];
    if (z!=b[2] && z!=a[2]) return false;
    for (auto p:o.punten) if (p[2]!=z || !past(a,b,p,0)) return false;
    for (std::size_t j=1;j+1<ops.size();++j) {
        const auto& g=ops[j];
        if (g.soort!="min" || g.vorm!="cyl" || g.as!=2 || !past(a,b,g.hoek,g.straal) ||
            g.hoek[2]>a[2] || g.hoek[2]+g.lengte<b[2]) return false;
        for (auto p:o.punten) if (afstand2(p,g.hoek)<=kw(g.straal)) return false;
        for (std::size_t k=1;k<j;++k)
            if (afstand2(g.hoek,ops[k].hoek)<=kw(g.straal+ops[k].straal)) return false;
    }
    const R lo=o.zijde==(z==b[2]?"buiten":"binnen")?z:z-o.d;
    const R hi=o.zijde==(z==b[2]?"binnen":"buiten")?z:z+o.d;
    std::vector<Lus> onder,boven;
    for (std::size_t j=1;j+1<ops.size();++j) {
        const auto& g=ops[j];
        const Omloop gat{m,g.hoek};
        gat.recht(g.straal,hi,g.straal,lo);
        onder.push_back(gat.ring(g.straal,lo));
        boven.push_back(keer(gat.ring(g.straal,hi)));
        m.opp=m.opp-2*pi()*kw(g.straal);
    }
    blok(m,op(a,2,lo),op(b,2,hi),onder,boven);
    return true;
}


// Doorsnede van de holte als de huid van de boring doorloopt in de
// zijwand. Loop langs de bewaarde cirkelboog, weg van de rechterwand.
void ingesneden(Model& m,P a,P b,P c,R r,Lus& kap) {
    const R x=b[0]-c[0],y=wortel(kw(r)-kw(x)),z=a[2],w=b[2];
    P p=op(c,2,z),v=p+P{x,-y,0},u=p+P{x,y,0};
    Lus l={op(a,2,z),P{b[0],a[1],z},boog(v,p),boog(p-r*as(1),p),
           boog(p-r*as(0),p),boog(p+r*as(1),p),u,op(b,2,z),P{a[0],b[1],z}};
    Lus boven;
    for (std::size_t i=0;i<l.size();++i) {
        const auto& rand=l[i];
        const P q=rand.p,t=l[(i+1)%l.size()].p,V=op(q,2,w),U=op(t,2,w);
        if (rand.soort.empty()) {
            boven.push_back(V);
            m.vlak({q,V,U,t});
        } else {
            const P d=op(p,2,w);
            boven.push_back(boog(V,d));
            m.cilinder({q,boog(V,d),U,boog(t,p)},c,as(2),r);
        }
    }
    m.vlak(l);
    kap=keer(boven);
    auto d=b-a;
    const R hoek=pi()-atan(y/x);
    const R doorsnee=d[0]*d[1]-(r*r*hoek+x*y);
    const R omtrek=2*(d[0]+d[1]-y+r*hoek);
    m.inhoud=m.inhoud-d[2]*doorsnee;
    m.opp=m.opp+d[2]*omtrek;
}

bool holte(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    const auto& g=ops[1];
    if (o.soort!="schil" || o.zijde!="binnen" || o.punten.empty() || g.soort!="min") return false;
    const P a=ops.front().hoek,b=a+ops.front().maten,c=g.hoek;
    const R r=g.straal,t=o.d;
    if (!past(a,b,c,r) || c[2]>a[2] || c[2]+g.lengte<b[2]) return false;
    bool gat=false,boven=false;
    for (auto p:o.punten) {
        if (op_mantel(p,c,r,a[2],b[2])) gat=true;
        else if (p[2]==b[2] && past(a,b,p,0) && afstand2(p,c)>r*r) boven=true;
        else return false;
    }
    if (gat==boven) return false;
    const Omloop h{m,c};
    const R s=gat?r:r+t;
    const P v=a+P{t,t,t},u=b-P{t,t,boven?R(0):t};
    for (int k=0;k<3;++k) if (v[k]>=u[k]) return false;
    if (!past(v,u,c,s)) {
        if (!boven || c[0]>=u[0] || c[0]+s==u[0] || c[0]-s<=v[0] ||
            c[1]-s<=v[1] || c[1]+s>=u[1]) return false;
        // De opening en de vloer hebben dezelfde doorsnede. Hun
        // oppervlaktebijdragen ten opzichte van het blok vallen weg.
        Lus kap;
        ingesneden(m,v,u,c,s,kap);
        blok(m,a,b,{h.ring(r,a[2])},{kap,keer(h.ring(r,b[2]))});
        h.recht(r,b[2],r,a[2]);
        m.opp=m.opp-2*pi()*kw(r);
        return true;
    }
    if (gat) {
        blok(m,a,b,{h.ring(r,a[2])},{keer(h.ring(r,b[2]))});
        h.recht(r,b[2],r,u[2]);
        h.recht(r,v[2],r,a[2]);
        m.vlak(keer(rechthoek(v,u,u[2])),{h.ring(r,u[2])});
        m.opp=m.opp+2*(u[0]-v[0])*(u[1]-v[1])-4*pi()*r*r;
    } else {
        blok(m,a,b,{h.ring(r,a[2])},{keer(rechthoek(v,u,b[2]))});
        m.vlak(h.ring(s,b[2]),{keer(h.ring(r,b[2]))});
        h.recht(r,b[2],r,a[2]);
        h.recht(s,v[2],s,b[2]);
        m.opp=m.opp-2*pi()*r*r;
    }
    m.vlak(rechthoek(v,u,v[2]),{keer(h.ring(s,v[2]))});
    wanden(m,v,u,true);
    auto d=u-v;
    m.inhoud=m.inhoud-d[0]*d[1]*d[2];
    m.opp=m.opp+2*(d[0]+d[1])*d[2];
    return true;
}

bool verticale_mantel(const Ops& ops,Model& m) {
    const auto& o=ops.back();
    const auto& g=ops[1];
    const P a=ops.front().hoek,b=a+ops.front().maten,c=g.hoek;
    const R r=g.straal,d=o.d;
    const bool nok=g.soort=="plus";
    if (!past(a,b,c,r)) return false;
    if (nok ? c[2]!=b[2] : (g.soort!="min" || c[2]>a[2] || c[2]+g.lengte<b[2])) return false;
    const R z=nok?b[2]:a[2],w=nok?c[2]+g.lengte:b[2];
    const Omloop wand{m,c};
    R laag,hoog;
    if (o.soort=="lossing") {
        if (o.punten.empty() || o.scheiding || o.richting[0]!=0 || o.richting[1]!=0 ||
            o.richting[2]==0 || abs(o.hoekgraden)>=90) return false;
        for (auto p:o.punten) if (!op_mantel(p,c,r,z,w)) return false;
        R k=tan(pi()*o.hoekgraden/180)*teken(o.richting[2])*(nok?-1:1);
        laag=r+(z-o.neutraal[2])*k;
        hoog=r+(w-o.neutraal[2])*k;
        if (laag<=0 || hoog<=0 || !past(a,b,c,laag) || !past(a,b,c,hoog)) return false;
        if (nok) wand.recht(laag,z,hoog,w);
        else wand.recht(hoog,w,laag,z);
    } else {
        if ((o.soort!="afrond" && o.soort!="afschuin") || o.randen.size()!=2 || !ringkeuze(o,wand.centrum(z),r) ||
            !ringkeuze(o,wand.centrum(w),r) || !o.verloop.empty() ||
            o.met_hoek || o.d2!=d || !o.punten.empty() || 2*d>w-z ||
            !past(a,b,c,r+d) || (nok && r<=d)) return false;
        laag=r+d;
        hoog=nok?r-d:r+d;
        auto rand=[&](R rr,R zz,R ss,R ww,R peil,R groot,int zin) {
            if (o.soort=="afrond") wand.rond(groot,d,peil,rr,zz,ss,ww,pi()*zin/2);
            else wand.recht(rr,zz,ss,ww);
        };
        if (nok) {
            rand(laag,z,r,z+d,z+d,laag,-1);
            wand.recht(r,z+d,r,w-d);
            rand(r,w-d,hoog,w,w-d,hoog,1);
        } else {
            rand(hoog,w,r,w-d,w-d,hoog,1);
            wand.recht(r,w-d,r,z+d);
            rand(r,z+d,laag,z,z+d,laag,1);
        }
    }
    if (nok) {
        blok(m,a,b,{}, {keer(wand.ring(laag,z))});
        m.vlak(wand.ring(hoog,w));
        m.opp=m.opp+pi()*(kw(hoog)-kw(laag));
    } else {
        blok(m,a,b,{wand.ring(laag,z)},{keer(wand.ring(hoog,w))});
        m.opp=m.opp-pi()*(kw(hoog)+kw(laag));
    }
    return true;
}


// Lossing van de twee kopvlakken van een dwarsboring. Het asinterval
// is affien in z, dus het gemiddelde op schijf én mantel is de waarde
// op de as. De snijcurven op de kopvlakken zijn ellipsen.
bool dwars(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    if (o.soort!="lossing" || g.soort!="min" || o.punten.empty() || o.scheiding ||
        o.richting[0]!=0 || o.richting[1]!=0 || o.richting[2]==0 ||
        abs(o.hoekgraden)>=90 || o.hoekgraden==0) return false;
    const P a=ops.front().hoek,b=a+ops.front().maten,c=g.hoek,d=b-a;
    const R r=g.straal;
    for (int j:{1,2}) if (c[j]-r<=a[j] || c[j]+r>=b[j]) return false;
    bool voor=false,achter=false;
    for (auto p:o.punten) {
        if (p[1]<=a[1] || p[1]>=b[1] || p[2]<=a[2] || p[2]>=b[2] ||
            kw(p[1]-c[1])+kw(p[2]-c[2])<=r*r) return false;
        if (p[0]==a[0]) voor=true;
        else if (p[0]==b[0]) achter=true;
        else return false;
    }
    if (!voor || !achter) return false;
    const R k=tan(pi()*o.hoekgraden/180)*teken(o.richting[2]),h=o.neutraal[2];
    auto breedte=[&](R z){return d[0]-2*k*(z-h);};
    for (auto z:{a[2],b[2]}) if (breedte(z)<=0 || a[0]+k*(z-h)<c[0] ||
        b[0]-k*(z-h)>c[0]+g.lengte) return false;
    auto rand=[&](R z){
        return rechthoek(a+as(0)*(k*(z-h)),b-as(0)*(k*(z-h)),z);
    };
    auto l=rand(a[2]),u=rand(b[2]);
    m.vlak(keer(l)); m.vlak(u);
    Lus gaten[2];
    P midden[2];
    for (int i=0;i<2;++i) {
        int j=2*i,e=i?1:3;
        m.vlak({l[j].p,l[j+1].p,u[j+1].p,u[j].p});
        int zin=i?-1:1;
        auto& p=midden[i]=op(c,0,(i?b[0]:a[0])+zin*k*(c[2]-h));
        for (auto v:{as(1),as(2)+as(0)*(k*zin),-as(1),-as(2)-as(0)*(k*zin)})
            gaten[i].push_back(ellips(p+v*r,p));
        m.vlak({l[e].p,l[(e+1)%4].p,u[(e+1)%4].p,u[e].p},{i?keer(gaten[i]):gaten[i]});
    }
    for (int i=0;i<4;++i) {
        int j=(i+1)%4;
        m.cilinder({gaten[1][i],gaten[1][j].p,ellips(gaten[0][j].p,midden[0]),gaten[0][i].p},c,as(0),r);
    }
    const R B=breedte(a[2])+breedte(b[2]),L=breedte(c[2]);
    m.inhoud=d[1]*d[2]*B/2-pi()*r*r*L;
    m.opp=B*(d[1]+d[2])+2*wortel(1+k*k)*(d[1]*d[2]-pi()*r*r)+2*pi()*r*L;
    return true;
}

bool halve_buis(const Ops& ops,Model& m) {
    const auto& g=ops[0];
    const auto& x=ops[1];
    const auto& o=ops[2];
    if (g.as!=2 || x.soort!="snij" || x.vorm!="box" || o.soort!="verdik" || o.punten.empty()) return false;
    const P c=g.hoek,a=x.hoek,b=a+x.maten;
    const R z=c[2],w=z+g.lengte,r=g.straal;
    if (a[0]>c[0]-r || b[0]<c[0]+r || a[1]!=c[1] || b[1]<c[1]+r ||
        a[2]>z || b[2]<w) return false;
    for (auto p:o.punten) if (p[1]<=c[1] || !op_mantel(p,c,r,z,w)) return false;
    R s=o.zijde=="buiten"?r:r-o.d,t=o.zijde=="binnen"?r:r+o.d;
    if (s<=0) return false;
    Omloop mantel{m,c};
    mantel.recht(s,w,s,z,2);
    mantel.recht(t,z,t,w,2);
    for (int i:{-1,1}) {
        auto p=op(c,2,i>0?w:z),q=op(c,2,i>0?z:w);
        Lus l={boog(p+t*as(0),p),boog(p+t*as(1),p),p-t*as(0),
               boog(p-s*as(0),p),boog(p+s*as(1),p),p+s*as(0)};
        m.vlak(i>0?l:keer(l));
        auto v=i*as(0);
        m.vlak({p+t*v,p+s*v,q+s*v,q+t*v});
    }
    m.opp=m.opp+pi()*(kw(t)-kw(s))+2*g.lengte*(t-s);
    return true;
}

bool halve_ring(const Ops& ops,Model& m) {
    const auto& g=ops.front();
    const auto& o=ops.back();
    if (o.soort!="schil" || g.begin!=0 || g.eind!=180 || o.zijde!="binnen") return false;
    const P c=g.hoek;
    const R R0=g.straal,r=g.eindstraal,s=r-o.d;
    if (s<=0 || R0<=r) return false;
    bool links=false,rechts=false;
    for (auto p:o.punten) {
        if (p[1]!=c[1] || kw(abs(p[0]-c[0])-R0)+kw(p[2]-c[2])>=r*r) return false;
        if (p[0]<c[0]) links=true; else rechts=true;
    }
    if (!links || !rechts) return false;
    Omloop ring{m,c};
    for (int zin:{1,-1}) {
        const R d=zin>0?r:s;
        for (int i=0;i<4;++i) {
            auto a=straal(i),b=straal(i+1);
            if (zin<0) std::swap(a,b);
            ring.rond(R0,d,c[2],R0+d*a[0],c[2]+d*a[1],R0+d*b[0],c[2]+d*b[1],zin*pi()/2,2);
        }
        const P p=c+zin*R0*as(0);
        auto lus=[&](R t){
            Lus l;
            for (auto v:{as(0),as(2),-as(0),-as(2)}) l.push_back(boog(p+v*t,p));
            return l;
        };
        m.vlak(lus(r),{keer(lus(s))});
    }
    m.opp=m.opp+2*pi()*(kw(r)-kw(s));
    return true;
}


// Recht geëxtrudeerde doorsnede met rechte en ronde stukken.
// Projecteer de gerichte koorden op de normaal en tel voor elke
// boog de cirkelsector minus zijn driehoek bij.
Lus zijwand(Model& m,const Lus& l,P n,R hoogte,R& omtrek,R& oppervlak) {
    P d=n*hoogte;
    Lus boven;
    for (std::size_t i=0;i<l.size();++i) {
        const auto& rand=l[i];
        const P p=rand.p,q=l[(i+1)%l.size()].p;
        oppervlak=oppervlak+dot(n,kruis(p,q))/2;
        if (rand.soort.empty()) {
            boven.push_back(p+d);
            m.vlak({p,q,q+d,p+d});
            omtrek=omtrek+norm(q-p);
        } else {
            const P c=rand.c,u=p-c,v=q-c;
            const R y=dot(n,kruis(u,v)),hoek=atan2(y,dot(u,v)),r=norm(u);
            boven.push_back(boog(p+d,c+d));
            m.cilinder({rand,q,boog(q+d,c+d),p+d},c,n,r);
            oppervlak=oppervlak+(kw(r)*hoek-y)/2;
            omtrek=omtrek+r*abs(hoek);
        }
    }
    return boven;
}
void uitrek(Model& m,const Lus& l,P n,R hoogte,const std::vector<Lus>& gaten={}) {
    R omtrek,oppervlak;
    auto boven=zijwand(m,l,n,hoogte,omtrek,oppervlak);
    std::vector<Lus> laag,hoog;
    for (auto& gat:gaten) {
        laag.push_back(keer(gat));
        hoog.push_back(zijwand(m,gat,n,hoogte,omtrek,oppervlak));
    }
    m.vlak(keer(l),laag);
    m.vlak(boven,hoog);
    m.inhoud=oppervlak*hoogte;
    m.opp=2*oppervlak+omtrek*hoogte;
}

bool dwarsprofiel(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    const P a=ops.front().hoek,b=a+ops.front().maten,c=op(g.hoek,1,b[1]);
    const R r=g.straal,t=o.d;
    if ((o.soort!="afrond" && o.soort!="afschuin") || !o.punten.empty() ||
        !o.verloop.empty() || g.hoek[1]>a[1] || g.hoek[1]+g.lengte<b[1]) return false;
    auto rand=[&](P p){return gekozen(o,op(p,1,a[1]),op(p,1,b[1]));};
    P links=op(a,1,b[1]),rechts=op(links,0,b[0]);
    Lus l;
    if (g.soort=="min" && o.randen.size()==2) {
        if (c[0]-r!=a[0] || c[0]+r!=b[0] || c[2]!=b[2] || c[2]-r<=a[2] ||
            !rand(c-r*as(0)) || !rand(c+r*as(0))) return false;
        // De boogmiddens liggen op afstand r+t van het hart van
        // de groef. Bij de afschuining geeft de koorde de hoek.
        const bool rond=o.soort=="afrond";
        if (t>=(rond?r:wortel(2)*r)) return false;
        R h=rond?2*wortel(r*t):t;
        if (c[2]-h<=a[2]) return false;
        P p=c+P{r,0,-h},q=c+P{-r,0,-h},u=p-t*as(0),v=q+t*as(0);
        R x=rond?r*(r-t)/(r+t):r-t*t/(2*r);
        R z=rond?r*h/(r+t):wortel(kw(r)-kw(x));
        l={links,rechts,rond?boog(p,u):Rand(p),boog(c+P{x,0,-z},c),
           rond?boog(c+P{-x,0,-z},v):Rand(c+P{-x,0,-z}),q};
    } else if (g.soort=="plus" && o.soort=="afrond" && o.randen.size()==4) {
        if (g.hoek[1]!=a[1] || g.lengte!=b[1]-a[1] || c[2]<=a[2] || c[2]>=b[2] ||
            c[0]-r<a[0] || c[0]+r>b[0]) return false;
        l={links};
        for (int zin:{-1,1}) {
            R z=zin<0?a[2]:b[2],h=zin*(z-c[2]);
            if (h>=r) return false;
            R x=wortel(kw(r)-kw(h)),u=wortel(kw(r+t)-kw(h+t));
            if (c[0]-u<=a[0] || c[0]+u>=b[0] ||
                !rand(c+P{-x,0,z-c[2]}) || !rand(c+P{x,0,z-c[2]})) return false;
            P p=c+P{zin*u,0,zin*(h+t)},q=c+P{-zin*u,0,zin*(h+t)};
            l.push_back(boog(op(p,2,z),p));
            l.push_back(boog(c+(p-c)*r/(r+t),c));
            l.push_back(boog(c+(q-c)*r/(r+t),q));
            l.push_back(op(q,2,z));
            if (zin<0) { l.push_back(rechts); l.push_back(b); }
            else l.push_back(op(links,2,b[2]));
        }
    } else return false;
    uitrek(m,l,-as(1),b[1]-a[1]);
    return true;
}

// Een halve cilinder met alle ribben afgerond is de som van een bol
// en een ingekort prisma op een cirkelsegment. De beide uiteinden
// van de koorde geven twee cilinderstroken en vier bolhoeken.
bool halfrond(const Ops& ops,Model& m) {
    const auto& g=ops[0];
    const auto& x=ops[1];
    const auto& o=ops[2];
    if (g.as!=2 || x.soort!="snij" || x.vorm!="box" || o.soort!="afrond" ||
        o.randen.size()!=6 || !o.verloop.empty()) return false;
    const P c=g.hoek,a=x.hoek,b=a+x.maten,X=as(0),Y=as(1),Zas=as(2),hoog=g.lengte*Zas;
    const R r=g.straal,t=o.d;
    if (a[0]>c[0]-r || b[0]<c[0]+r || a[1]!=c[1] || b[1]<c[1]+r ||
        a[2]>c[2] || b[2]<c[2]+g.lengte || 2*t>=r || 2*t>=g.lengte) return false;
    for (auto p:{c,c+hoog}) if (!gekozen(o,p-r*X,p+r*X) || !gekozen(o,p-r*X,p+r*(X+Y))) return false;
    for (auto v:{X,-X}) if (!gekozen(o,c+r*v,c+r*v+hoog)) return false;
    R s=r-t,h=g.lengte-2*t,l=wortel(kw(s)-kw(t)),hoek=atan(l/t);
    R oppervlak=s*s*hoek-t*l,omtrek=2*(s*hoek+l);
    m.inhoud=h*(oppervlak+t*omtrek+pi()*t*t)+
        2*t*(oppervlak+pi()*omtrek*t/4+2*pi()*t*t/3);
    m.opp=h*(omtrek+2*pi()*t)+2*oppervlak+pi()*omtrek*t+4*pi()*t*t;
    const P p=t*Y-l*X,q=t*Y+l*X,u=s*Y,d=t*Zas,f=h*Zas;
    Lus omlijsting={p-t*Y,boog(q-t*Y,q),boog(q*r/s,P{}),
                    boog(Y*r,P{}),boog(p*r/s,p)};
    auto van=c+d;
    for (std::size_t i=0;i<omlijsting.size();++i) {
        auto& e=omlijsting[i];
        P v=van+e.p,w=van+omlijsting[(i+1)%omlijsting.size()].p;
        if (i==0) m.vlak({v,w,w+f,v+f});
        else {
            P k=van+e.c;
            m.cilinder({boog(v,k),w,boog(w+f,k+f),v+f},k,Zas,i==1 || i==4?t:r);
        }
    }
    for (int zin:{-1,1}) {
        P midden=zin<0?van:van+f,eind=midden+zin*d;
        auto lus=[&](Lus lusje){return zin<0?keer(lusje):lusje;};
        m.vlak(lus({eind+p,boog(eind+q,eind),boog(eind+u,eind)}));
        m.cilinder(lus({midden+p-t*Y,boog(midden+q-t*Y,midden+q),eind+q,
                          boog(eind+p,midden+p)}),midden+p,X,t);
        for (int k:{0,1}) {
            P v=k?u:q,w=k?p:u;
            m.torus(lus({boog(midden+v*r/s,midden),boog(midden+w*r/s,midden+w),
                         boog(eind+w,eind),boog(eind+v,midden+v)}),midden,Zas,s,t);
            P j=k?p:q,aa=k?j*r/s:j-t*Y,bb=k?j-t*Y:j*r/s;
            m.bol(lus({boog(midden+aa,midden+j),boog(midden+bb,midden+j),
                       boog(eind+j,midden+j)}),midden+j,t);
        }
    }
    return true;
}


// Een afgeronde rechthoek wordt vastgelegd door de vier boogcentra.
// Bij een negatieve afstand is de cirkel door de as gegaan en komen
// twee verschoven vlakken direct bij elkaar.
struct Kamer {
    Model& m;
    P a,b;                            // grondplaat
    P v,u;                            // rechthoek van de boogcentra
    R z,w,r;                          // begin, einde en oorspronkelijke straal
    bool nok=false,door=false;
    P hoek(int i,R peil) const {
        return {i%4==0 || i%4==3?u[0]:v[0],i%4<2?u[1]:v[1],peil};
    }
    R opp() const { return (u[0]-v[0])*(u[1]-v[1]); }
    R omtrek() const { return 2*(u[0]-v[0]+u[1]-v[1]); }
    R doorsnede(R t) const { return opp()+omtrek()*t+(t>0?pi():R(4))*kw(t); }
    Lus lus(R t,R peil) const {
        Lus l;
        for (int i=0;i<4;++i) {
            P c=hoek(i,peil);
            if (t>0) {
                l.push_back(boog(c+t*straal(i),c));
                l.push_back(c+t*straal(i+1));
            } else l.push_back(c+t*(straal(i)+straal(i+1)));
        }
        return l;
    }
    bool gekozen_bodem(const Op& o) const {
        if (o.randen.size()!=8) return false;
        for (int i=0;i<4;++i) {
            auto c=hoek(i,z);
            if (!gekozen(o,c+r*straal(i),c+r*straal(i+1)) ||
                !gekozen(o,c+r*straal(i+1),hoek(i+1,z)+r*straal(i+1))) return false;
        }
        return true;
    }
    bool gekozen_zijden(const Op& o) const {
        bool vlakken[8]={};
        for (auto& p:o.punten) {
            if (p[2]<=z || p[2]>=w) return false;
            bool gevonden=false;
            for (int i=0;i<4;++i) {
                auto c=hoek(i,z),d=hoek(i+1,z);
                auto n=straal(i+1),e=straal(i);
                if (dot(p-c,n)==r && dot(p-c,e)<0 && dot(p-d,e)>0)
                    gevonden=vlakken[2*i]=true;
                if (dot(p-c,n)>0 && dot(p-c,e)>0 && op_mantel(p,c,r,z,w))
                    gevonden=vlakken[2*i+1]=true;
            }
            if (!gevonden) return false;
        }
        return std::all_of(vlakken,vlakken+8,[](bool k){return k;});
    }
    Lus gericht(Lus l) const {return nok?l:keer(l);}
    void recht(R laag,R hoog,R s,R t) const {
        const R h=hoog-laag;
        if (s<=0) {
            auto l=lus(s,laag),g=lus(s,hoog);
            for (int i=0;i<4;++i) {
                int j=(i+1)%4;
                m.vlak(gericht({l[i].p,l[j].p,g[j].p,g[i].p}));
            }
            m.inhoud=m.inhoud-h*doorsnede(s);
            m.opp=m.opp+h*(omtrek()+8*s);
            return;
        }
        const int groei=teken(t-s);
        for (int i=0;i<4;++i) {
            auto p=hoek(i,laag),q=hoek(i,hoog),n=straal(i),e=straal(i+1);
            m.vlak(gericht({p+s*e,hoek(i+1,laag)+s*e,hoek(i+1,hoog)+t*e,q+t*e}));
            auto l=gericht({boog(p+s*n,p),p+s*e,boog(q+t*e,q),q+t*n});
            if (groei==0) m.cilinder(l,p,as(2),s);
            else m.kegel(l,p,groei*as(2),s,atan(abs((t-s)/h)));
        }
        m.inhoud=m.inhoud+(nok?1:-1)*h*(opp()+omtrek()*(s+t)/2+pi()*(s*s+s*t+t*t)/3);
        m.opp=m.opp+wortel(kw(h)+kw(t-s))*(omtrek()+pi()*(s+t));
    }
    void vloer(R t) const {
        const int zin=nok?-1:1;
        const R s=r-zin*t;
        blok(m,a,b,{}, {keer(nok?lus(s,z):lus(r,w))});
        m.vlak(nok?lus(r,w):lus(s,z));
        m.opp=m.opp+zin*(doorsnede(s)-doorsnede(r));
        recht(z+t,w,r,r);
        for (int i=0;i<4;++i) {
            P p=hoek(i,z),q=hoek(i,z+t),u0=hoek(i+1,z),u1=hoek(i+1,z+t);
            P n=straal(i),e=straal(i+1);
            m.cilinder(gericht({p+s*e,boog(u0+s*e,u1+s*e),u1+r*e,boog(q+r*e,q+s*e)}),
                       q+s*e,n,t);
            Lus l;
            if (s>0) l.push_back(boog(p+s*n,p));
            l.push_back(boog(p+s*e,q+s*e));
            l.push_back(boog(q+r*e,q));
            l.push_back(boog(q+r*n,q+s*n));
            if (s>0) m.torus(gericht(l),q,as(2),s,t);
            else m.bol(gericht(l),q,t);
        }
        const R L=omtrek()+2*pi()*s;
        m.inhoud=m.inhoud-zin*t*(doorsnede(s)+zin*pi()*L*t/4+2*pi()*kw(t)/3);
        m.opp=m.opp+pi()*t*(L/2+zin*2*t);
    }
};


// Een vierkante nok op een plaat met vier afgeronde staande ribben en een afgeronde voet: de
// afgeronde rechthoek van de nok (vier boogcentra) en de vloerafronding.
bool kamer(const Ops& ops,Model& m) {
    const auto& g=ops[1];
    const auto& o=ops.back();
    if (g.vorm!="box" || g.soort!="plus") return false;
    const P a=ops.front().hoek,b=a+ops.front().maten;
    P onder=g.hoek,boven=g.hoek+g.maten;
    const R z=onder[2],w=boven[2];
    if (ops.size()!=4 || onder[2]!=b[2] || ops[2].soort!="afrond" ||
        ops[2].randen.size()!=4 || !ops[2].verloop.empty()) return false;
    const R r=ops[2].d;
    if (r<=0) return false;
    P v=onder+P{r,r,0},u=boven-P{r,r,0};
    for (int j:{0,1}) if (onder[j]<=a[j] || boven[j]>=b[j] || u[j]<=v[j]) return false;
    Kamer k{m,a,b,v,u,z,w,r,true,z==a[2]};
    for (int i=0;i<4;++i) {
        auto n=straal(i)+straal(i+1);
        if (!gekozen(ops[2],k.hoek(i,z)+r*n,k.hoek(i,w)+r*n)) return false;
    }
    if (k.door) return false;
    if (o.soort=="afrond" && k.gekozen_bodem(o)) {
        if (!o.verloop.empty()) return false;
        if (o.d>=w-z || !past(a,b,u,r+o.d) || !past(a,b,v,r+o.d)) return false;
        k.vloer(o.d);
        return true;
    }
    return false;
}



// Dezelfde kamerwand met omgekeerde zin dient als afgeronde doos.
// Bij t ≥ r gaat de boog uit de binnenwand en snijden de twee
// rechte zijden elkaar op de verschoven hoek.
bool ronde_doos(const Ops& ops,Model& m) {
    if (ops.size()!=3 || ops[1].soort!="afrond" || ops[1].randen.size()!=4 ||
        !ops[1].verloop.empty()) return false;
    const auto& g=ops[0];
    const auto& o=ops.back();
    const P a=g.hoek,b=a+g.maten;
    const R z=a[2],w=b[2],r=ops[1].d;
    if (2*r>=g.maten[0] || 2*r>=g.maten[1]) return false;
    const P v=a+P{r,r,0},u=b-P{r,r,0};
    Kamer k{m,a,b,v,u,z,w,r,true};
    for (int i=0;i<4;++i) {
        P d=r*(straal(i)+straal(i+1));
        if (!gekozen(ops[1],k.hoek(i,z)+d,k.hoek(i,w)+d)) return false;
    }
    if (o.soort=="lossing") {
        if (o.scheiding || o.richting[0]!=0 || o.richting[1]!=0 ||
            o.richting[2]==0 || !k.gekozen_zijden(o)) return false;
        R helling=-teken(o.richting[2])*tan(o.hoekgraden*pi()/180);
        R s=r+(z-o.neutraal[2])*helling,t=r+(w-o.neutraal[2])*helling;
        if (s<=0 || t<=0) return false;
        k.recht(z,w,s,t);
        m.vlak(keer(k.lus(s,z)));
        m.vlak(k.lus(t,w));
        m.opp=m.opp+k.doorsnede(s)+k.doorsnede(t);
        return true;
    }
    if (o.soort!="schil" || o.zijde!="binnen" || o.punten.empty()) return false;
    for (auto p:o.punten) {
        R rest;
        for (int j:{0,1}) rest=rest+kw(p[j]-std::clamp(p[j],v[j],u[j]));
        if (p[2]!=w || rest>=r*r) return false;
    }
    k.recht(z,w,r,r);
    m.vlak(keer(k.lus(r,z)));
    m.opp=m.opp+2*k.doorsnede(r);
    const R d=o.d,s=r-d;
    if (z+d>=w || 2*d>=g.maten[0] || 2*d>=g.maten[1]) {
        m.vlak(k.lus(r,w));
        return true;
    }
    k.nok=false;
    k.recht(z+d,w,s,s);
    m.vlak(k.lus(r,w),{keer(k.lus(s,w))});
    m.vlak(k.lus(s,z+d));
    return true;
}

// Dwarsdoorsnede van een blok met evenwijdige boringen. Begin telkens
// vóór de zijde met uitwendige normaal straal(i,k), materiaal links.
Lus kader(P a,P b,int k) {
    return {op(a,(k+1)%3,b[(k+1)%3]),op(b,k,a[k]),op(a,(k+2)%3,b[(k+2)%3]),a};
}
struct Gat {
    P c;
    R r;
    // -1 is een hele cirkel, 0..3 een snede met precies één zijvlak.
    // Raakcontacten, verdwenen gaten en een snede bij een hoek weigeren.
    int snede(P a,P b,int k) const {
        int kant=-1;
        for (int i=0;i<4;++i) {
            R x=dot((i<2?b:a)-c,straal(i,k));
            if (x>r) continue;
            if (x<=-r || x==r || kant!=-1)
                throw NietOndersteund("boring raakt of passeert de grens van het blok");
            kant=i;
        }
        return kant;
    }
    // Van de ene snijlijn naar de andere langs de buitenkant van
    // de opening. Via het verste punt zijn beide bogen korter dan π.
    void boogpaar(Lus& l,const P& begin,const P& normaal) const {
        l.push_back(boog(begin,c));
        l.push_back(boog(c-r*normaal,c));
    }
};

// Snij de nieuwe dragers onderling. Een opening mag op een zijde
// uitkomen of met een andere opening samensmelten. De doorsnede zelf
// bepaalt zowel de maten als de georiënteerde lussen voor de uitvoer.
void boorprofiel(Model& m,P a,P b,int k,std::vector<Gat> gaten) {
    const P n=as(k);
    auto grond=kader(a,b,k);
    std::array<Lus,4> inham;
    std::vector<Lus> binnen;
    const auto aantal=gaten.size();
    std::vector<std::size_t> buur(aantal,aantal);
    for (std::size_t i=0;i<aantal;++i) {
        auto& g=gaten[i];
        g.c[k]=a[k];
        for (std::size_t j=0;j<i;++j) {
            const auto& h=gaten[j];
            const P d=g.c-h.c;
            R d2=dot(d,d);
            if (d2>kw(g.r+h.r)) continue;
            if (d2==kw(g.r+h.r) || d2<=kw(g.r-h.r) || buur[i]!=aantal || buur[j]!=aantal)
                throw NietOndersteund("raakcontact, insluiting of meervoudig snijdende boringen");
            buur[i]=j;
            buur[j]=i;
        }
    }
    for (std::size_t i=0;i<aantal;++i) {
        const auto& g=gaten[i];
        int s=g.snede(a,b,k);
        if (s>=0) {
            auto& l=inham[s];
            if (!l.empty() || buur[i]!=aantal)
                throw NietOndersteund("meervoudige snede bij de blokzijde");
            P u=straal(s,k);
            R x=dot(grond[s].p-g.c,u);
            P midden=g.c+x*u,arm=wortel(kw(g.r)-kw(x))*kruis(n,u);
            g.boogpaar(l,midden-arm,u);
            l.emplace_back(midden+arm);
        } else if (buur[i]==aantal) {
            binnen.push_back(keer(cirkel(g.c,g.r,k)));
        } else if (i<buur[i]) {
            // De gemeenschappelijke koorde staat loodrecht op de
            // hartlijn. Gebruik dezelfde eindpunten voor beide mantels.
            const auto& h=gaten[buur[i]];
            P d=h.c-g.c,u=een(d);
            R d2=dot(d,d),t=(d2+kw(g.r)-kw(h.r))/(2*d2);
            P midden=g.c+t*d,arm=wortel(kw(g.r)-kw(t)*d2)*kruis(n,u);
            auto& l=binnen.emplace_back();
            g.boogpaar(l,midden-arm,u);
            h.boogpaar(l,midden+arm,-u);
        }
    }
    Lus buiten;
    for (int i=0;i<4;++i) {
        buiten.push_back(grond[i]);
        buiten.insert(buiten.end(),inham[i].begin(),inham[i].end());
    }
    uitrek(m,buiten,n,b[k]-a[k],binnen);
}

// Bepaal de keuzes op de oude grens, ook als zij door de ingreep
// verdwijnen. Een verschuiving volgt de materiaalnormaal, bij een
// boorwand dus naar de as. De snijlengte van de boor speelt daarna
// geen rol meer: beide kopvlakken begrenzen de gehele mantel.
bool wijzig_gaten(const Ops& ops,Model& m,int k) {
    P a=ops.front().hoek,b=a+ops.front().maten;
    const auto& o=ops.back();
    std::vector<Gat> gaten;
    bool open=false;
    for (std::size_t i=1;i+1<ops.size();++i) {
        const auto& g=ops[i];
        if (g.soort!="min" || g.vorm!="cyl" || g.as!=k ||
            g.hoek[k]>a[k] || g.hoek[k]+g.lengte<b[k]) return false;
        Gat gat{op(g.hoek,k,a[k]),g.straal};
        for (auto& h:gaten) {
            P d=h.c-gat.c;
            if (dot(d,d)<=kw(h.r+gat.r)) return false;
        }
        if (gat.snede(a,b,k)>=0) open=true;
        gaten.push_back(gat);
    }
    std::array<bool,6> vlak{};
    std::vector<bool> wand(gaten.size());
    for (auto& p:o.punten) {
        int f=-1;
        for (int j=0;j<3;++j) {
            if (p[j]>a[j] && p[j]<b[j]) continue;
            if (f!=-1 || (p[j]!=a[j] && p[j]!=b[j])) return false;
            f=2*j+(p[j]==b[j]);
        }
        bool gevonden=false;
        for (std::size_t j=0;j<gaten.size();++j) {
            auto& g=gaten[j];
            P d=op(p-g.c,k,0);
            R rest=dot(d,d)-kw(g.r);
            if (rest>0) continue;
            if (rest<0 || f!=-1 || o.soort=="verplaats" || gevonden || wand[j]) return false;
            gevonden=wand[j]=true;
        }
        if (!gevonden) {
            if (f<0 || open || vlak[f] || o.soort=="verwijder") return false;
            vlak[f]=true;
        }
    }
    for (int f=0;f<6;++f) if (vlak[f]) {
        int j=f/2;
        R& x=(f%2?b:a)[j];
        x=x+(o.soort=="verplaats"?o.schuif[j]:(f%2?o.d:-o.d));
    }
    for (int j=0;j<3;++j) if (a[j]>=b[j]) return false;
    std::vector<Gat> over;
    for (std::size_t i=0;i<gaten.size();++i) {
        auto g=gaten[i];
        if (wand[i]) {
            if (o.soort=="verwijder") continue;
            g.r=g.r-o.d;
            if (g.r<=0) return false;
        }
        over.push_back(g);
    }
    boorprofiel(m,a,b,k,std::move(over));
    return true;
}

// In de meridiaan verbindt de rand een verticale wand en een
// horizontale opening of vloer. Bij wegnemen van die overgang komen
// beide uiteinden weer op (r,z). Een andere rand behoudt zijn profiel.
bool wijzig_boorrand(const Ops& ops,Model& m,int k) {
    const auto &g=ops[1],&rand=ops[2],&o=ops.back();
    if (g.soort!="min" || g.vorm!="cyl" || o.soort!="verwijder" ||
        (rand.soort!="afrond" && rand.soort!="afschuin") || rand.met_hoek ||
        !rand.verloop.empty() || !rand.punten.empty() || rand.d!=rand.d2) return false;
    const P a=ops.front().hoek,b=a+ops.front().maten,c=g.hoek;
    const R r=g.straal,d=rand.d;
    R z[]={std::max(a[k],c[k]),std::min(b[k],c[k]+g.lengte)};
    const bool vrij[]={z[0]==a[k],z[1]==b[k]};
    if (!vrij[0] && !vrij[1]) return false;
    const Omloop gat{m,c,k};
    const P diagonaal=r*(straal(0,k)+straal(1,k));
    bool aan[2]{};
    std::size_t aantal=0;
    R breedte=r;
    for (int i:{0,1}) {
        P p=gat.centrum(z[i]);
        if (!gekozen(rand,p-diagonaal,p+diagonaal)) continue;
        if (!vrij[i] && d>=r) return false;
        if (vrij[i]) breedte=r+d;
        aan[i]=true;
        ++aantal;
    }
    if (aantal!=rand.randen.size() || z[1]-z[0]<=(aan[0]+aan[1])*d ||
        Gat{c,breedte}.snede(a,b,k)>=0) return false;
    for (auto& p:o.punten) {
        int i=aan[0] && p[k]<z[0]+d?0:1;
        R t=(i?-1:1)*(p[k]-z[i]);
        if (!aan[i] || t<=0 || t>=d) return false;
        P v=op(p-c,k,0);
        R u=(vrij[i]?1:-1)*(norm(v)-r);
        if (u<=0 || u>=d) return false;
        if (rand.soort=="afrond" ? kw(d-t)+kw(d-u)!=kw(d) : t+u!=d) return false;
        aan[i]=false;
    }
    auto grond=kader(a,b,k);
    R omtrek,oppervlak,h=b[k]-a[k];
    auto dek=zijwand(m,grond,as(k),h,omtrek,oppervlak);
    m.inhoud=h*oppervlak;
    m.opp=2*oppervlak+h*omtrek;
    for (int i:{0,1}) {
        R s=r;
        if (aan[i]) {
            const int zin=vrij[i]?1:-1;
            s=r+zin*d;
            R w=z[i]+(i?-d:d);
            R r0=i?s:r,r1=i?r:s,z0=i?z[i]:w,z1=i?w:z[i];
            if (rand.soort=="afrond") gat.rond(s,d,w,r0,z0,r1,z1,zin*pi()/2);
            else gat.recht(r0,z0,r1,z1);
        }
        Lus l=gat.ring(s,z[i]);
        if (i) l=keer(l);
        Lus kap=i?dek:keer(grond);
        if (vrij[i]) m.vlak(kap,{l});
        else { m.vlak(kap); m.vlak(l); }
        m.opp=m.opp+(vrij[i]?-1:1)*pi()*kw(s);
    }
    gat.recht(r,z[1]-(aan[1]?d:R(0)),r,z[0]+(aan[0]?d:R(0)));
    return true;
}

// Een doorlopende sleuf met een ronde kop. De rechte wanden raken
// de cilinder op de diameter. Na het wegnemen van de keten liggen
// beide buren op hetzelfde zijvlak en wordt de mond één segment.
bool sluit_sleuf(const Ops& ops,Model& m,int k) {
    const auto &g=ops[1].vorm=="cyl"?ops[1]:ops[2],&f=ops[1].vorm=="box"?ops[1]:ops[2];
    const auto& o=ops.back();
    if (g.vorm!="cyl" || f.vorm!="box" || g.soort!="min" || f.soort!="min" ||
        o.soort!="verwijder" || o.punten.size()!=3) return false;
    const P a=ops.front().hoek,b=a+ops.front().maten,c=g.hoek,v=f.hoek,w=v+f.maten;
    R r=g.straal;
    if (v[k]>a[k] || w[k]<b[k] || c[k]>a[k] || c[k]+g.lengte<b[k] ||
        Gat{c,r}.snede(a,b,k)>=0) return false;
    for (int i=0;i<4;++i) {
        P u=straal(i,k),t=straal(i+1,k);
        R mond=dot((i<2?b:a)-c,u);
        int j=(k+2-i%2)%3;
        if (dot((i<2?v:w)-c,u)!=0 || dot((i<2?w:v)-c,u)<mond ||
            v[j]!=c[j]-r || w[j]!=c[j]+r) continue;
        bool gezien[3]{};
        for (auto& p:o.punten) {
            if (p[k]<=a[k] || p[k]>=b[k]) return false;
            R x=dot(p-c,u),y=dot(p-c,t);
            if (x<0 && kw(x)+kw(y)==kw(r)) gezien[0]=true;
            else if (x>0 && x<mond && abs(y)==r) gezien[y>0?1:2]=true;
            else return false;
        }
        if (!gezien[0] || !gezien[1] || !gezien[2]) return false;
        blok(m,a,b);
        return true;
    }
    return false;
}

} // namespace

bool editboring9(const Ops& ops,Model& m) {
    if (ops.front().vorm!="box" || ops.size()<3) return false;
    const int k=ops[1].vorm=="cyl"?ops[1].as:ops[2].as;
    if (k<0) return false;
    if (ops.size()==4 && (ops[1].vorm=="box" || ops[2].vorm=="box")) return sluit_sleuf(ops,m,k);
    if (ops.size()==4 && ops[2].vorm.empty()) return wijzig_boorrand(ops,m,k);
    return wijzig_gaten(ops,m,k);
}

bool boring9(const Ops& ops,Model& m) {
    if (ops.size()<2) return false;
    for (auto& g:ops) if (g.draai) return false;
    if (ops.front().vorm=="torus" && ops.size()==2) return halve_ring(ops,m);
    if (ops.size()<3) return false;
    if (ops.front().vorm=="cyl" && ops.size()==3) return halve_buis(ops,m) || halfrond(ops,m);
    if (ops.front().vorm!="box") return false;
    if (groei(ops,m) || plaat(ops,m) || kamer(ops,m) || ronde_doos(ops,m)) return true;
    if (ops.size()!=3 || ops[1].vorm!="cyl") return false;
    if (ops[1].as==0) return dwars(ops,m);
    if (ops[1].as==1) return dwarsprofiel(ops,m);
    if (ops[1].as!=2) return false;
    return holte(ops,m) || verticale_mantel(ops,m);
}

// Bepaal alle snijvlakken van een rechthoekige frees op een ronde as.
// Als alleen de koppen en de oorspronkelijke mantels overblijven, liggen
// hun nieuwe snijcirkels vast, ook bij een afvlakking op een kegel.
bool editas9(const Ops& ops,Model& m) {
    if (ops.size()!=3 && ops.size()!=4) return false;
    for (auto& o:ops) if (o.draai) return false;
    const auto &g=ops.front(),&f=ops[ops.size()-2],&o=ops.back();
    if (g.soort!="basis" || (g.vorm!="cyl" && g.vorm!="kegel") || g.as<0 ||
        f.vorm!="box" || (f.soort!="min" && f.soort!="snij") ||
        o.soort!="verwijder" || o.punten.empty()) return false;
    const int k=g.as,x=(k+1)%3,y=(k+2)%3;
    const P c=g.hoek,a=f.hoek-c,b=a+f.maten;
    const R h=g.lengte,r=g.straal,s=g.eindstraal,klein=std::min(r,s),groot=std::max(r,s);
    R gat=0;
    if (ops.size()==4) {
        const auto& d=ops[1];
        if (d.soort!="min" || d.vorm!="cyl" || d.as!=k ||
            d.hoek[x]!=c[x] || d.hoek[y]!=c[y] || d.hoek[k]>c[k] ||
            d.hoek[k]+d.lengte<c[k]+h) return false;
        gat=d.straal;
    }
    if (gat>=klein || a[k]>=h || b[k]<=0) return false;

    // Bewijs dat iedere drager een stuk overhoudt en elk freesvlak
    // samenhangend is. Een uitwendige snede blijft buiten de boring.
    // Van binnenuit ligt het ene uiteinde geheel in de boring en het
    // andere geheel in het materiaal. Elke strook sluit dus op dat
    // laatste uiteinde aan, ook op een tussenliggend kopvlak van de frees.
    auto verste=[&](int i){return std::max(kw(a[i]),kw(b[i]));};
    if (f.soort=="snij") {
        if (a[k]>0 || b[k]<h || verste(x)+verste(y)<=kw(groot)) return false;
        for (int i:{x,y}) if (a[i]>=-gat || b[i]<=gat) return false;
    } else {
        bool open=false;
        for (int i:{x,y}) for (int t:{-1,1}) {
            const R u=t>0?a[i]:-b[i],v=t>0?b[i]:-a[i],w=verste(i==x?y:x);
            if ((u>gat && v>=groot) ||
                (kw(u)+w<kw(gat) && v>gat && kw(v)+w<kw(klein))) open=true;
        }
        if (!open) return false;
    }

    // De radiale afstanden op een rechthoek vullen een interval.
    // De buitenstraal is affien in de hoogte. Positieve oppervlakte
    // vergt strikte overlap met de open schijf of ring op die hoogte.
    auto buiten=[&](R z){return r+(s-r)*z/h;};
    std::size_t aantal=0;
    for (int i=0;i<3;++i) for (auto peil:{a[i],b[i]}) {
        if (i==k && (peil<=0 || peil>=h)) continue;
        const P p=op(a,i,peil),q=op(b,i,peil);
        auto dicht=[&](int j){return kw(std::clamp(R(0),p[j],q[j]));};
        auto ver=[&](int j){return std::max(kw(p[j]),kw(q[j]));};
        const R lim=std::max(buiten(std::max(R(0),p[k])),buiten(std::min(h,q[k])));
        if (dicht(x)+dicht(y)>=kw(lim) || ver(x)+ver(y)<=kw(gat)) continue;
        const int j=(i+1)%3,l=(i+2)%3;
        auto erop=[&](const P& punt) {
            P v=punt-c;
            if (v[i]!=peil || v[j]<=p[j] || v[j]>=q[j] || v[l]<=p[l] || v[l]>=q[l] ||
                v[k]<=0 || v[k]>=h) return false;
            R d=kw(v[x])+kw(v[y]);
            return (gat==0 || d>kw(gat)) && d<kw(buiten(v[k]));
        };
        if (std::count_if(o.punten.begin(),o.punten.end(),erop)!=1) return false;
        ++aantal;
    }
    if (aantal!=o.punten.size()) return false;

    const Omloop aswand{m,c,k};
    const R z=c[k],w=z+h;
    aswand.recht(r,z,s,w);
    std::vector<Lus> onder,boven;
    if (gat>0) {
        aswand.recht(gat,w,gat,z);
        onder.push_back(aswand.ring(gat,z));
        boven.push_back(keer(aswand.ring(gat,w)));
    }
    m.vlak(keer(aswand.ring(r,z)),onder);
    m.vlak(aswand.ring(s,w),boven);
    m.opp=m.opp+pi()*(kw(r)+kw(s)-2*kw(gat));
    return true;
}

} // namespace wkern::bew
