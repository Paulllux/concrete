// Doorsnede van drie cilinders met acht driesneden: exacte B-rep, inhoud en net.
#include "driesnede.h"
#include "dwars.h"
#include "boogflux.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "wis.h"

namespace wkern::vrij {
namespace {
using namespace dwarsvlak;
using I=i::Drie;
using B=algebra::Breuk;
using Vak=std::array<std::array<B,2>,3>;

I kruisproduct(const Punt& u,const Punt& v) {
    I w;
    for (int j=0;j<3;++j) {
        auto k=(j+1)%3,l=(j+2)%3;
        w[j]=Z(u[k])*v[l]-Z(u[l])*v[k];
    }
    return w;
}
Z dot(const Punt& u,const Punt& v) { return Z(u[0])*v[0]+Z(u[1])*v[1]+Z(u[2])*v[2]; }
I dwars(const Punt& u,const Punt& v) {
    auto n=dot(v,v),c=dot(u,v);
    I w;
    for (int j=0;j<3;++j) w[j]=n*u[j]-c*v[j];
    return w;
}

// Gerichte gehele onder- en bovengrens van een lineaire vorm, gedeeld
// door 2^bits. Het interval van het ruimtelijk punt blijft behouden.
G projectie(const Vak& vak,const I& w,const Punt& p,int bits) {
    Z l,h,n=Z(1).schuif(bits);
    for (int j=0;j<3;++j) {
        auto& v=vak[j];
        int i=w[j].teken()<0;
        l+=((v[i].t-v[i].n*p[j])*w[j]*n).deel_vloer(v[i].n);
        h-=((v[1-i].n*p[j]-v[1-i].t)*w[j]*n).deel_vloer(v[1-i].n);
    }
    return {l,h,n};
}
int kant(const G& t) { return t.laag.teken()>0 ? 1:t.hoog.teken()<0 ? -1:0; }

struct Boog {
    Id i,j,l,r; // dragers en knopen met x(l) < x(r)
    int sy,sz,nul0,nul1;
};
struct Grafiek {
    std::array<Basis,3> assen;
    std::array<algebra::Drager,3> d;
    std::vector<Boog> bogen;
    std::vector<int> richting; // hoekzin per halfribbe
};

void takken(Geometrie& g,Grafiek& t,Id i) {
    const Id j=(i+1)%3,k=(i+2)%3;
    auto& a=t.d[i]; auto& b=t.d[j];
    auto& f=t.assen[i];
    auto u=dwars(a.as,b.as),v=dwars(b.as,a.as),w=kruisproduct(a.as,b.as);
    struct Grens { int sy,sz; G x; Id id; };
    std::vector<Grens> rij;
    for (int bits=64;;bits*=2) {
        rij.clear();
        // Een driesnede op een keerpunt vraagt samenvoeging van twee takken.
        // Alleen doorgaan zodra alle acht open-takposities bewezen zijn.
        if (bits>2048) throw NietOndersteund("driesnede op takgrens");
        for (Id h=0;h<8;++h) {
            auto vak=g.knopen[h].omsluit(bits);
            int sy=kant(projectie(vak,u,b.p,bits)),sz=kant(projectie(vak,v,a.p,bits));
            if (!sy || !sz) break;
            rij.push_back({sy,sz,projectie(vak,w,a.p,bits),h});
        }
        if (rij.size()!=8) continue;
        std::stable_sort(rij.begin(),rij.end(),[](auto& l,auto& r){return vergelijk(l.x.laag,r.x.laag)<0;});
        bool vrij=true;
        for (int m=0;m<8;++m) for (int n=0;n<m;++n)
            if (rij[n].sy==rij[m].sy && rij[n].sz==rij[m].sz &&
                vergelijk(rij[n].x.hoog,rij[m].x.laag)>=0) vrij=false;
        if (vrij) break;
    }
    Id curve=Id(g.krommen.size());
    g.krommen.emplace_back(a,b);
    auto l=-f.R,r=f.R;
    if (vergelijk(l,f.d-f.r)<0) l=f.d-f.r;
    if (vergelijk(r,f.d+f.r)>0) r=f.d+f.r;
    struct Einde { Id id=geen; int nul=0; bool binnen=false; };
    std::map<std::array<int,3>,Einde> grenzen;
    auto eind=[&](int kant,int sy,int sz) {
        const Q x=kant ? r:l;
        auto y2=f.B(x),z2=f.A(x);
        const int nul=(!y2.teken())+2*(!z2.teken());
        if (nul!=1 && nul!=2) throw NietOndersteund("dubbele takgrens driesnede");
        auto key=std::array<int,3>{kant,nul==1 ? 0:sy,nul==2 ? 0:sz};
        if (grenzen.count(key)) return grenzen.at(key);
        V p=f.o-f.ex*(-x);
        auto m=nul==1 ? f.ez*sz:f.ey*sy;
        auto rad=nul==1 ? z2:y2;
        auto as=vector(t.d[k].as);
        auto u0=uit(p-vector(t.d[k].p),as),v0=uit(m,as);
        auto l0=in(u0,u0)+rad*in(v0,v0)-kw(Q(t.d[k].r))*in(as,as);
        auto l1=2*in(u0,v0);
        int teken=l0.teken();
        if (!teken) teken=l1.teken();
        else if (l1.teken()==-teken) teken*=vergelijk(kw(l0),rad*kw(l1));
        if (!teken) throw NietOndersteund("driesnede op keerpunt");
        Einde e{geen,nul,teken<0};
        if (e.binnen) {
            e.id=Id(g.knopen.size());
            g.knopen.push_back(radicaalpunt(p,m,rad));
        }
        grenzen.emplace(key,e);
        return e;
    };
    for (int sy:{-1,1}) for (int sz:{-1,1}) {
        auto p=eind(0,sy,sz);
        auto voeg=[&](Einde q) {
            if (p.binnen) {
                if (q.id==geen || p.id==geen) throw std::logic_error("ontbrekende wisselknoop");
                t.bogen.push_back({curve,j,p.id,q.id,sy,sz,p.nul,q.nul});
            }
            p=q;
        };
        // Acht verschillende geïsoleerde punten bereiken de graadgrens
        // 2·2·2. Ieder heeft multipliciteit één, dus wisselt het teken.
        for (auto& m:rij) if (sy==m.sy && sz==m.sz) voeg({m.id,0,!p.binnen});
        auto q=eind(1,sy,sz);
        if (p.binnen!=q.binnen) throw std::logic_error("ongelijke takpariteit");
        voeg(q);
    }
}

void lussen(BRep& b,Grafiek& grafiek) {
    auto& h=b.halfribben;
    std::array<std::map<Id,Id>,3> begin;
    for (auto& e:grafiek.bogen) {
        Id r=Id(b.ribben.size()),i=Id(h.size());
        Kromme c{-1}; c.definitie=e.i;
        // (nA × nB)·w heeft teken -sy sz. De hoek neemt langs de
        // gekozen richting toe met teken -sy op A, en -sz op B.
        Id p=e.l,q=e.r;
        if (e.sy==e.sz) std::swap(p,q);
        b.ribben.push_back({p,q,i,i+1,c});
        h.push_back({p,geen,i+1,geen,r});
        h.push_back({q,geen,i,geen,r});
        grafiek.richting.push_back(-e.sy); grafiek.richting.push_back(-e.sz);
        if (!begin[e.i].emplace(p,i).second || !begin[e.j].emplace(q,i+1).second)
            throw NietOndersteund("dubbele uitgaande boog");
    }
    b.schillen.emplace_back();
    for (Id i=0;i<3;++i) {
        Id banden[2]{geen,geen};
        auto vlak=[&](std::vector<Id> rij) {
            auto id=Id(b.vlakken.size());
            Drager d{-1,0}; d.definitie=i;
            b.schillen[0].vlakken.push_back(id);
            for (auto l:rij) b.lussen[l].vlak=id;
            b.vlakken.push_back({d,1,0,std::move(rij)});
        };
        for (auto [p,j]:begin[i]) {
            if (h[j].lus!=geen) continue;
            Id l=Id(b.lussen.size()),a=j;
            int wissels=0;
            do {
                if (h[a].lus!=geen) throw std::logic_error("dubbele halfribbe");
                auto volgende=begin[i].at(h[h[a].tegen].begin);
                wissels+=grafiek.richting[a]!=grafiek.richting[volgende];
                h[a].volgende=volgende;
                h[a].lus=l;
                a=volgende;
            } while (a!=j);
            b.lussen.push_back({j,geen});
            if (wissels==2) vlak({l});
            else if (!wissels && banden[grafiek.richting[j]<0]==geen) banden[grafiek.richting[j]<0]=l;
            else throw NietOndersteund("niet-monotone cilinderlus");
        }
        if (banden[0]!=geen || banden[1]!=geen) {
            if (banden[0]==geen || banden[1]==geen) throw std::logic_error("open cilinderband");
            vlak({banden[0],banden[1]});
        }
    }
}

G hoogte(const Vak& vak,const I& w,const Punt& p,int bits) {
    auto h=projectie(vak,w,p,bits);
    Z n=w[0]*w[0]+w[1]*w[1]+w[2]*w[2];
    auto d=n.schuif(2*bits).wortel_vloer();
    Z l=(h.laag*h.noemer).deel_vloer(h.laag.teken()<0 ? d:d+1);
    Z r=-((-h.hoog*h.noemer).deel_vloer(h.hoog.teken()>0 ? d:d+1));
    return {l,r,h.noemer};
}
G bijdrage(const Grafiek& t,const std::vector<algebra::Punt>& knopen,std::size_t bits) {
    int p=int(bits)+64;
    std::vector<Vak> v;
    for (auto& k:knopen) v.push_back(k.omsluit(p));
    G som;
    for (auto& e:t.bogen) {
        auto& a=t.d[e.i]; auto& b=t.d[e.j];
        auto w=kruisproduct(a.as,b.as);
        auto l=hoogte(v[e.l],w,a.p,p),r=hoogte(v[e.r],w,a.p,p);
        som=som+boogflux(a,b,e.sy,e.sz,l,r,e.nul0,e.nul1,bits);
    }
    return som;
}

Net net(const BRep& b,const Grafiek& t) {
    auto& h=b.halfribben;
    Net n;
    auto& p=n.monsters;
    for (auto& k:b.vrij->knopen) {
        auto v=k.omsluit(40);
        p.push_back({v[0][0].waarde(),v[1][0].waarde(),v[2][0].waarde()});
    }
    auto dotm=[](const M& a,const M& c) { return a[0]*c[0]+a[1]*c[1]+a[2]*c[2]; };
    auto min=[](const M& a,const M& c)->M { return {a[0]-c[0],a[1]-c[1],a[2]-c[2]}; };
    auto benader=[](const V& v)->M { return {v[0].waarde(),v[1].waarde(),v[2].waarde()}; };
    std::vector<std::vector<Id>> ribben;
    const auto pi=pi_d;
    for (auto& e:t.bogen) {
        auto& rij=ribben.emplace_back();
        auto& f=t.assen[e.i];
        auto o=benader(f.o),u=benader(f.ex),v=benader(f.ey),w=benader(f.ez);
        auto R=f.R.waarde(),r=f.r.waarde(),d=f.d.waarde();
        auto l=dotm(min(p[e.l],o),u),h1=dotm(min(p[e.r],o),u);
        rij.push_back(e.l);
        for (int j=1;j<48;++j) {
            double x=l+(h1-l)*(1-wis::cos(pi*j/48))/2;
            auto y=e.sy*std::sqrt(std::max(0.,(r-x+d)*(r+x-d)));
            auto z=e.sz*std::sqrt(std::max(0.,(R-x)*(R+x)));
            rij.push_back(Id(p.size()));
            auto& m=p.emplace_back();
            for (int k=0;k<3;++k) m[k]=o[k]+u[k]*x+v[k]*y+w[k]*z;
        }
        rij.push_back(e.r);
    }
    auto keten=[&](Id l,int zin) {
        std::vector<Id> rij;
        Id a=b.lussen[l].begin,j=a;
        do {
            auto k=h[j].volgende;
            if (t.richting[j]!=zin && t.richting[k]==zin) { a=k; break; }
            j=k;
        } while (j!=a);
        j=a;
        do {
            auto& r=ribben[h[j].ribbe];
            if (r.front()==h[j].begin) rij.insert(rij.end(),r.begin(),r.end()-1);
            else rij.insert(rij.end(),r.rbegin(),r.rend()-1);
            j=h[j].volgende;
        } while (j!=a && t.richting[j]==zin);
        rij.push_back(h[j].begin);
        if (zin<0) std::reverse(rij.begin(),rij.end());
        return rij;
    };
    for (auto& vlak:b.vlakken) {
        auto a=keten(vlak.lussen[0],1),c=keten(vlak.lussen.back(),-1);
        auto& d=t.d[vlak.drager.definitie];
        auto o=benader(vector(d.p)),u=benader(vector(d.as));
        auto lengte=std::sqrt(dotm(u,u));
        for (auto& v:u) v/=lengte;
        auto radiaal=[&](Id i) {
            auto q=min(p[i],o);
            auto langs=dotm(q,u);
            for (int k=0;k<3;++k) q[k]-=langs*u[k];
            return q;
        };
        auto x=radiaal(a.front());
        M y{u[1]*x[2]-u[2]*x[1],u[2]*x[0]-u[0]*x[2],u[0]*x[1]-u[1]*x[0]};
        auto hoek=[&](Id i) { auto v=radiaal(i); return wis::atan2(dotm(y,v),dotm(x,v)); };
        // Topologie en zin van de lussen liggen al vast. Kies nu alleen
        // de diagonalen van de weergavestrook in de uitgerolde mantel.
        if (vlak.lussen.size()==2) {
            c.pop_back();
            auto it=std::min_element(c.begin(),c.end(),[&](Id l,Id r){return std::abs(hoek(l))<std::abs(hoek(r));});
            std::rotate(c.begin(),it,c.end());
            c.push_back(c.front());
        }
        auto hoeken=[&](const std::vector<Id>& rij) {
            std::vector<double> waarden{hoek(rij[0])};
            for (std::size_t j=1;j<rij.size();++j) {
                double w=hoek(rij[j]);
                if (w<waarden.back()-pi) w+=2*pi;
                waarden.push_back(w);
            }
            return waarden;
        };
        auto l=hoeken(a),r=hoeken(c);
        auto drie=[&](Id i,Id j,Id k) {
            if (i!=j && j!=k && k!=i) n.driehoeken.push_back({i,j,k});
        };
        std::size_t i=0,j=0;
        while (i+1<a.size() || j+1<c.size()) {
            if (j+1==c.size() || (i+1<a.size() && l[i+1]<=r[j+1])) {
                drie(a[i],a[i+1],c[j]); ++i;
            } else {
                drie(a[i],c[j+1],c[j]); ++j;
            }
        }
    }
    return n;
}
}

std::optional<BRep> driesnede(const std::vector<Bewerking>& ops) {
    if (ops.size()!=3 || ops[1].soort!=Soort::snij || ops[2].soort!=Soort::snij) return {};
    for (auto& a:ops) if (a.vorm!=Vorm::cyl) return {};
    BRep b;
    b.vrij=std::make_shared<Geometrie>();
    auto& g=*b.vrij;
    auto t=std::make_shared<Grafiek>();
    for (Id i=0;i<3;++i) {
        auto& a=ops[i];
        auto& f=t->assen[i];
        f=basis(a,ops[(i+1)%3]);
        if (f.trim || f.gelijk || f.haaks) return {};
        t->d[i]=algebra::cilinder(a.hoek,a.richting,a.straal);
        g.dragers.push_back(t->d[i]);
    }
    auto s=algebra::snij(t->d[0],t->d[1],t->d[2]);
    if (s.component || s.punten.size()!=8) return {};
    g.knopen=std::move(s.punten);
    for (Id i=0;i<3;++i) takken(g,*t,i);
    lussen(b,*t);
    g.bereken=[t,k=g.knopen](std::size_t bits){return bijdrage(*t,k,bits);};
    g.net=[t](const BRep& grens){return net(grens,*t);};
    return b;
}
}
