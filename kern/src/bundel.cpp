// Radiale orde van de dragers rond een ribbe (bundel), ook bij gedraaide plaatsing.
#include "bundel.h"
#include "draaiblok.h"
#include "invloed.h"
#include "radicaal.h"
#include <algorithm>

namespace wkern::vrij::rand {
namespace {
using Q=algebra::Breuk;
using R=Radicaal;
struct Straal {
    Id d;
    R x,y;
    Q k;
    int zin;
    bool tweede() const { return y.teken()<0 || (!y.teken() && x.teken()<0); }
};
int vergelijk_hoek(const Straal& a,const Straal& b) {
    if (a.tweede()!=b.tweede()) return a.tweede()?1:-1;
    if (int z=(a.y*b.x-a.x*b.y).teken()) return z;
    return vergelijk(a.k,b.k);
}

struct Dragerdeel {
    Id i;
    int as,zin;
    bool vlak;
    Q peil,r,helling;
    std::array<Q,3> p;
    bool bol=false;
};
Dragerdeel lees(const Model& m,Id i,const Bewerking& b) {
    auto j=i;
    while (j && m.d[j-1].op==m.d[i].op) --j;
    auto f=b.fijn.get();
    Dragerdeel d{i,0,1,m.d[i].vorm==Vorm::box};
    for (int k=0;k<3;++k) d.p[k]=f?Q(f->hoek[k],f->noemer):Q(b.hoek[k]);
    if (b.vorm==Vorm::box) {
        d.as=(i-j)/2;
        d.zin=(i-j)%2 ? 1:-1;
        d.peil=d.p[d.as];
        if (d.zin==1) d.peil=d.peil+(f?Q(f->maten[d.as],f->noemer):Q(b.maten[d.as]));
    } else if (b.vorm==Vorm::bol) {
        d.bol=true;
        d.r=f?Q(f->straal,f->noemer):Q(b.straal);
    } else {
        if (b.vorm!=Vorm::cyl && b.vorm!=Vorm::kegel)
            throw NietOndersteund("onbekende drager in bundel");
        int a=-1;
        for (int k=0;k<3;++k) {
            int z=f?f->richting[k].teken():(b.richting[k]>0)-(b.richting[k]<0);
            if (!z) continue;
            if (a!=-1) throw NietOndersteund("schuine as bij een samenvallende snijboog");
            a=k; d.zin=z;
        }
        if (a==-1) throw NietOndersteund("nulrichting in bundel");
        d.as=a;
        Q h=f?Q(f->lengte,f->noemer):Q(b.lengte);
        d.r=f?Q(f->straal,f->noemer):Q(b.straal);
        if (d.vlak) {
            bool eind=(i-j==2)==bool(d.r.teken());
            d.peil=d.p[a]+(eind?h*d.zin:Q{});
            if (!eind) d.zin=-d.zin;
        } else if (b.vorm==Vorm::kegel) {
            auto r=f?Q(f->eindstraal,f->noemer):Q(b.eindstraal);
            d.helling=(r-d.r)*d.zin/h;
        }
    }
    return d;
}

// Ook een eigen plaatsing is mogelijk als de as na de transformatie
// een coördinaatas blijft. De gehele roostergrenzen moeten samenvallen.
void plaats(Dragerdeel& d,const Bewerking& b) {
    auto mat=beweging(*b.draai,b.eenheid,200);
    auto exact=[](const G& x) {
        if (vergelijk(x.laag,x.hoog)) throw NietOndersteund("onbesliste plaatsing van bundel");
        return Q(x.laag,x.noemer);
    };
    auto p=d.p;
    int as0=d.as,as1=-1;
    if (d.vlak) p[as0]=d.peil;
    for (int j=0;j<3;++j) {
        d.p[j]=exact(mat[4*j+3]);
        for (int i=0;i<3;++i) d.p[j]=d.p[j]+exact(mat[4*j+i])*p[i];
        if (d.bol) continue;
        auto z=exact(mat[4*j+as0]);
        if (!z.teken()) continue;
        if (as1>=0 || vergelijk(z,z.teken())) throw NietOndersteund("schuine bundelas");
        as1=j;
        d.helling=d.helling*z;
        d.zin*=z.teken();
    }
    if (!d.bol) {
        if (as1<0) throw NietOndersteund("ontbrekende bundelas");
        d.as=as1;
        if (d.vlak) d.peil=d.p[as1];
    }
}
}

Q decimaal(const std::string& s) {
    auto p=s.find_first_of("eE");
    auto cijfers=s.substr(0,p);
    std::int64_t e=p==s.npos ? 0:std::stoi(s.substr(p+1));
    if ((p=cijfers.find('.'))!=s.npos) {
        e-=std::int64_t(cijfers.size()-p-1);
        cijfers.erase(p,1);
    }
    if (e<-500 || e>500) throw NietOndersteund("schaal van de draai");
    if (e>=0) return Geheel::lees(cijfers.append(std::size_t(e),'0'));
    return {Geheel::lees(cijfers),Geheel::lees("1"+std::string(std::size_t(-e),'0'))};
}

// Een ongedraaide drager die de draaiing in zichzelf overvoert: een vlak loodrecht op de
// draaias, of een cilinder, kegel of bol op de draaias. Zonder verschuiving zijn zijn
// coordinaten in het gedraaide kader dezelfde.
bool invariant(const Dragerdeel& d,const Plaatsing& draai,Maat eenheid) {
    if (draai.binnen) return false;
    auto& t=draai.getallen;
    int k=-1;
    for (int j=0;j<3;++j) if (decimaal(t[j]).teken()) {
        if (k>=0) return false;
        k=j;
    }
    if (k<0) return false;
    for (int j=7;j<10;++j) if (decimaal(t[j]).teken()) return false;
    const Q mm=Q(Geheel(eenheid))*Q(1000);
    auto op_as=[&]{
        for (int j=0;j<3;++j) if (j!=k && vergelijk(d.p[j],decimaal(t[4+j])*mm)) return false;
        return true;
    };
    if (d.bol) return op_as();
    if (d.vlak) return d.as==k;
    return d.as==k && op_as();
}

// Gebruik het normale snijvlak van de ribbe. De positieve halve tak
// (-ny,nx) heeft het negatieve gebied links. Een cirkel buigt daar
// met +1/r, op de tegengestelde tak met -1/r. Na het samenvoegen van
// gelijke dragers bepaalt dit de volledige orde van lijnen en cirkels.
std::optional<std::vector<Sector>> bundel(const Model& m,const std::vector<Bewerking>& ops,bool lokaal,
                          std::pmr::vector<int>& teken,Id a,Id c,const Tak& t,S x,const V& p) {
    // Een drager met onzeker teken kan alleen een ribbe leveren als
    // de hele uitdrukking van minstens twee betrokken tekens afhangt.
    // Toets alle combinaties, inclusief de geometrisch onbereikbare.
    std::vector<Id> incident;
    for (Id i=0;i<m.d.size();++i)
        if (m.bron[i]==i && (i==a || i==c || !teken[i])) incident.push_back(i);
    const std::vector<Sector> leeg;
    if (incident.size()<=10) {
        std::vector<bool> cellen(std::size_t(1)<<incident.size());
        unsigned relevant=0;
        for (unsigned j=0;j<cellen.size();++j) {
            for (unsigned k=0;k<incident.size();++k) teken[incident[k]]=(j>>k)&1 ? 1:-1;
            cellen[j]=m.materiaal(teken,geen,0,geen,0);
            for (unsigned bit=1;bit<=j;bit*=2)
                if ((j&bit) && cellen[j]!=cellen[j-bit]) relevant|=bit;
        }
        if (!(relevant&(relevant-1))) return leeg;
        // De oneindige drager van een ver verwijderd voorwerp kan ook
        // door de hele boog gaan. Als de uitdrukking onafhankelijk is
        // van dat teken, mag die drager geen eigenaar van de boog zijn.
        unsigned aantal=0;
        for (unsigned k=0;k<incident.size();++k) {
            bool actief=(relevant&(1u<<k))!=0;
            teken[incident[k]]=actief?0:-1;
            aantal+=actief;
        }
        if (teken[a] || teken[c]) return leeg;
        if (aantal==2) return std::nullopt;
    } else {
        teken[a]=teken[c]=0;
        auto actief=invloed(m,teken);
        if (!actief[a] || !actief[c]) return leeg;
        unsigned aantal=0;
        for (auto i:incident) {
            if (actief[i]) ++aantal;
            else teken[i]=-1;
        }
        if (aantal==2) return std::nullopt;
    }
    // Gemeenschappelijk kader: hebben alle gedraaide dragers dezelfde plaatsing en voeren de
    // andere die draaiing in zichzelf over, dan beslist de bundel exact in het lokale kader.
    // Alleen de richting van de ribbe vraagt dan de draaiing (met intervallen).
    const Bewerking* kader=nullptr;
    if (!lokaal) {
        bool kan=true;
        for (Id i=0;i<m.d.size() && kan;++i) if (m.bron[i]==i && (i==a || i==c || !teken[i])) {
            auto& b=ops[m.d[i].op];
            if (!b.draai) continue;
            if (!kader) kader=&b;
            else kan=*b.draai==*kader->draai && b.eenheid==kader->eenheid;
        }
        for (Id i=0;i<m.d.size() && kan && kader;++i) if (m.bron[i]==i && (i==a || i==c || !teken[i])) {
            auto& b=ops[m.d[i].op];
            kan=b.draai || (b.eenheid==kader->eenheid && invariant(lees(m,i,b),*kader->draai,b.eenheid));
        }
        if (!kan) kader=nullptr;
    }
    std::array<S,9> rot;
    if (kader) {
        auto mat=beweging(*kader->draai,kader->eenheid,200);
        for (int j=0;j<3;++j) for (int k=0;k<3;++k) rot[3*j+k]=van(mat[4*j+k]);
    }
    auto wereld=[&](const V& v) {
        V w;
        for (int j=0;j<3;++j) w[j]=rot[3*j]*v[0]+rot[3*j+1]*v[1]+rot[3*j+2]*v[2];
        return w;
    };
    auto lokaal_kader=[&](const V& v) {
        if (!kader) return v;
        V w;
        for (int k=0;k<3;++k) w[k]=rot[k]*v[0]+rot[3+k]*v[1]+rot[6+k]*v[2];
        return w;
    };
    std::vector<Dragerdeel> vlakken,mantels;
    for (Id i=0;i<m.d.size();++i) if (m.bron[i]==i && (i==a || i==c || !teken[i])) {
        auto& b=ops[m.d[i].op];
        auto d=lees(m,i,b);
        if (!lokaal && b.draai && !kader) plaats(d,b);
        (d.vlak?vlakken:mantels).push_back(std::move(d));
    }
    std::vector<Straal> rij;
    auto voeg=[&](Id i,R nx,R ny,Q k=0) {
        rij.push_back({i,-ny,nx,k,1});
        rij.push_back({i,ny,-nx,-k,-1});
    };
    V normaal;
    if (t.kaart.lijn && vlakken.size()==2 && vlakken[0].as!=vlakken[1].as) {
        // De twee vlakken leveren de canonieke parameter, ook wanneer
        // een van beide vlakken na klassering volledig verdwijnt.
        auto& u=vlakken[0]; auto& v=vlakken[1];
        const int aslijn=3-u.as-v.as;
        for (auto& d:mantels) {
            if (d.bol || d.as!=aslijn || d.helling.teken()) throw NietOndersteund("onbewezen gedeelde beschrijvende");
            Q dx=u.peil-d.p[u.as],dy=v.peil-d.p[v.as];
            if (vergelijk(dx*dx+dy*dy,d.r*d.r)) throw NietOndersteund("onbesliste ligging op beschrijvende");
            voeg(d.i,dx,dy,Q(1)/d.r);
        }
        if (a!=v.i || c!=u.i) return leeg;
        voeg(u.i,u.zin,0); voeg(v.i,0,v.zin);
        normaal=kruis(as(u.as),as(v.as));
    } else if (t.kaart.lijn && vlakken.size()<=1 && mantels.size()>=2) {
        // De gemeenschappelijke beschrijvende projecteert op een
        // snijpunt van twee cirkels. Gebruik de radicale as en bepaal
        // het teken van de loodrechte uitwijking uit de ingesloten tak.
        auto& u=mantels[0]; auto& v=mantels[1];
        int i=(u.as+1)%3,j=(u.as+2)%3;
        for (auto& d:mantels) if (d.bol || d.as!=u.as || d.helling.teken())
            throw NietOndersteund("verschillende assen op lijnbundel");
        Q dx=v.p[i]-u.p[i],dy=v.p[j]-u.p[j],l=dx*dx+dy*dy;
        if (!l.teken()) throw NietOndersteund("concentrische lijnbundel");
        Q f=(l+u.r*u.r-v.r*v.r)/(2*l),q=u.r*u.r/l-f*f;
        if (q.teken()<0) throw NietOndersteund("geen gedeelde beschrijvende");
        R h;
        if (q.teken()) {
            auto z=lokaal_kader(p-m.d[u.i].p);
            auto get=[](const Q& w){return van(algebra::inhoud::grenzen(w));};
            int s=(get(dx)*z[j]-get(dy)*z[i]).teken();
            if (!s) throw NietOndersteund("onbesliste tak van lijnbundel");
            h=R::wortel(q)*s;
        }
        R x0=R(u.p[i]+f*dx)-h*dy,y0=R(u.p[j]+f*dy)+h*dx;
        Id eigenaar=geen,andere=geen;
        for (auto& d:mantels) {
            R x1=x0-d.p[i],y1=y0-d.p[j];
            if (vergelijk(x1*x1+y1*y1,R(d.r*d.r)))
                throw NietOndersteund("onbewezen lijnbundel");
            voeg(d.i,x1,y1,Q(1)/d.r);
            auto& e=m.d[d.i];
            auto z=in(p-e.p,e.w);
            // Slechts één actieve kaart mag de boog uitgeven. De
            // eindkappen knippen haar op elke wissel van eigenaar.
            if (z.teken()==1 && (e.h-z).teken()==1) {
                andere=eigenaar;
                eigenaar=d.i;
            }
        }
        if (!vlakken.empty()) {
            auto& d=vlakken[0];
            if (d.as==u.as || vergelijk(d.as==i?x0:y0,R(d.peil)))
                throw NietOndersteund("vlak buiten lijnbundel");
            voeg(d.i,d.as==i?d.zin:0,d.as==j?d.zin:0);
        }
        if (andere==geen) {
            if (eigenaar==geen || vlakken.empty()) return leeg;
            andere=vlakken[0].i;
        }
        if (m.d[eigenaar].vorm==Vorm::kegel && m.d[andere].vorm==Vorm::cyl)
            std::swap(eigenaar,andere);
        if (a!=eigenaar || c!=andere) return leeg;
        normaal=as(u.as);
    } else if (!t.kaart.lijn && vlakken.size()==1 && mantels.size()>=2) {
        // In (rho,z) zijn cilinder en kegel recht. De bol levert
        // een cirkel met zijn eigen gerichte kromming.
        auto& v=vlakken[0]; auto& u=mantels[0];
        auto straal2=[&](const Dragerdeel& d) {
            auto z=v.peil-d.p[v.as],r=d.r+d.helling*z;
            if (!d.bol && (v.as!=d.as || r.teken()<=0))
                throw NietOndersteund("onbewezen meridiaan in cirkelbundel");
            return d.bol ? r*r-z*z:r*r;
        };
        auto r2=straal2(u);
        if (r2.teken()<=0) throw NietOndersteund("ontbrekende bundelcirkel");
        for (auto& d:mantels) {
            if (vergelijk(r2,straal2(d)))
                throw NietOndersteund("onbewezen gedeelde eindcirkel");
            for (int k=0;k<3;++k) if (k!=v.as && vergelijk(d.p[k],u.p[k]))
                throw NietOndersteund("verschillende middelpunten in cirkelbundel");
            if (d.bol) voeg(d.i,R::wortel(r2),v.peil-d.p[v.as],Q(1)/d.r);
            else voeg(d.i,1,-d.helling);
        }
        if (a!=u.i || c!=v.i) return leeg;
        voeg(v.i,0,v.zin);
        normaal=kruis(lokaal_kader(p-m.d[a].p),as(v.as));
    } else throw NietOndersteund("onbewezen meervoudige snijboog");

    V stap;
    for (int k=0;k<3;++k) stap[k]=t.kaart.p[k].af(x)-p[k]*t.kaart.d.af(x);
    if (kader) normaal=wereld(normaal);
    int ori=in(stap,normaal).teken();
    if (!ori) throw NietOndersteund("onbesliste richting van bundel");
    std::stable_sort(rij.begin(),rij.end(),[](auto& l,auto& r){ return vergelijk_hoek(l,r)<0; });
    for (std::size_t j=1;j<rij.size();++j)
        if (!vergelijk_hoek(rij[j-1],rij[j])) throw NietOndersteund("gelijke gerichte kromming in bundel");
    for (auto& s:rij) teken[s.d]=-s.zin;
    auto materiaal=[&]{ return m.materiaal(teken,geen,0,geen,0); };
    bool vorig=materiaal();
    std::vector<std::pair<Id,int>> overgang;
    for (auto& s:rij) {
        teken[s.d]=-s.zin;
        bool nu=materiaal();
        if (nu!=vorig) overgang.emplace_back(s.d,nu?s.zin:-s.zin);
        vorig=nu;
    }
    std::vector<Sector> uit;
    for (std::size_t j=vorig?1:0;j<overgang.size();j+=2) {
        auto begin=overgang[j],eind=overgang[(j+1)%overgang.size()];
        if (begin.first!=eind.first)
            uit.push_back({eind.first,begin.first,eind.second,begin.second,ori});
    }
    return uit;
}
}
