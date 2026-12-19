// Offsetkrommen en -vlakken en rolbolovergangen als NURBS, met gecontroleerde fout.
#include "npas.h"

namespace wkern::nurbs {
namespace {
using namespace pasvorm;
const P z{0,0,1};

Kromme verschuif(Kromme k,P d) {
    for (auto& p:k.p) p=p+d;
    return k;
}
P verplaats(const Kromme& k,double t,P as,double afstand) {
    auto [p,d]=k.raak(t);
    P n=kruis(d,as);
    eis(norm(n)>1e-13,"geen normaal langs het profiel");
    return p+n*(afstand/norm(n));
}

struct Paar { Kromme basis,parallel; };

// Gebruik voor beide krommen dezelfde homogene noemer. Dan blijft de
// invoer van graad <= 10 exact bij graadverhoging en zijn alle lineaire
// combinaties van de twee krommen opnieuw splines met dezelfde knopen.
Paar evenwijdig(Lichaam& g,const Kromme& k,P as,double d,double a=0,double b=1) {
    eis(k.g<=graad && a>=0 && a<b && b<=1 && d!=0,"onbruikbare parallelkromme");
    const Interpolatie fit;
    const double tol=std::min(5e-10,2e-9*std::abs(d));
    Paar uit{{graad,Rij(graad+1,0),{},{}},{graad,Rij(graad+1,0),{},{}}};
    auto voeg=[&](Kromme& doel,const Kromme& boog,double einde) {
        auto i=doel.p.empty()?0:1;
        doel.p.insert(doel.p.end(),boog.p.begin()+i,boog.p.end());
        doel.w.insert(doel.w.end(),boog.w.begin()+i,boog.w.end());
        doel.k.insert(doel.k.end(),graad,(einde-a)/(b-a));
    };
    auto vak=[&](auto& zelf,double u,double v,int diepte)->void {
        RijPolen p,q,w;
        auto tijd=[&](double t){return t==1?v:u+(v-u)*t;};
        const P o=k(u);
        for (int i=0;i<=graad;++i) {
            double t=tijd(fit.t[i]),h=k.gewicht(t);
            w[i]={h,0,0};
            p[i]=(k(t)-o)*h;
            q[i]=(verplaats(k,t,as,d)-o)*h;
        }
        p=fit.pas(p); q=fit.pas(q); w=fit.pas(w);
        std::vector<P> x,y;
        Rij gew;
        for (int i=0;i<=graad;++i) {
            eis(w[i].x>0,"ongeldig gewicht in offset");
            gew.push_back(w[i].x);
            x.push_back(o+p[i]/w[i].x);
            y.push_back(o+q[i]/w[i].x);
        }
        auto l=bezier(x,gew),r=bezier(y,gew);
        double fout=0;
        // Onafhankelijke meetpunten. In de tweede richting van het
        // rolvlak en het regelvlak zijn de gewichten positief. De fout
        // op iedere tussenrij is dus hoogstens die van de slechtste rij.
        for (int i=0;i<=4*graad+1;++i) {
            double s=double(i)/(4*graad+1),t=tijd(s);
            fout=std::max({fout,norm(k(t)-l(s)),norm(verplaats(k,t,as,d)-r(s))});
        }
        if (fout>tol) {
            eis(diepte<12,"gemeten fout van parallelkromme te groot");
            zelf(zelf,u,(u+v)/2,diepte+1);
            zelf(zelf,(u+v)/2,v,diepte+1);
            return;
        }
        for (int i=0;i<=2*graad;++i) {
            double t=double(i)/(2*graad);
            auto raak=l.raak(t).second;
            eis(dot(raak,r.raak(t).second)>1e-7*dot(raak,raak),
                "parallelkromme bereikt een keerpunt in het bewaarde interval");
        }
        g.afwijking=std::max(g.afwijking,fout);
        eis(uit.basis.p.size()+graad<=1024,"te veel intervallen in de parallelkromme");
        voeg(uit.basis,l,v);
        voeg(uit.parallel,r,v);
    };
    for (std::size_t i=k.g;i<k.p.size();++i) {
        double u=std::max(a,k.k[i]),v=std::min(b,k.k[i+1]);
        if (u<v) vak(vak,u,v,0);
    }
    uit.basis.k.push_back(1);
    uit.parallel.k.push_back(1);
    return uit;
}

// Een boog heeft in ieder normaalvlak zijn twee raakpunten A,B en
// het snijpunt C van de raaklijnen. Voor de rolbol is het middelpunt
// A+B-C. De gewichten geven de kwartcirkel, ook na anisotroop schalen.
Kromme doorsnede(P a,P c,P b,Overgang o) {
    if (o.soort==Overgang::lijnstuk) return lijn(a,b);
    if (o.soort==Overgang::g2) return bezier({a,(a+c)/2,c,(c+b)/2,b});
    double w=std::sqrt(.5);
    if (o.soort==Overgang::conisch) {
        eis(o.rho>0 && o.rho<1,"rho van kegelsnede buiten (0,1)");
        w=o.rho/(1-o.rho);
    }
    return bezier({a,c,b},{1,w,1});
}

Lap overgang(const Kromme& a,const Kromme& c,const Kromme& b,Overgang o) {
    eis(a.k==b.k && a.k==c.k && a.w==b.w && a.w==c.w,"onverenigbare raaklijnen");
    Lap l;
    l.gu=a.g; l.ku=a.k;
    for (std::size_t i=0;i<a.p.size();++i) {
        auto k=doorsnede(a.p[i],c.p[i],b.p[i],o);
        l.gv=k.g; l.kv=k.k;
        l.p.push_back(k.p);
        for (auto& w:k.w) w*=a.w[i];
        l.w.push_back(k.w);
    }
    return l;
}

// Eén rechte extrusie met een gladde, rondgaande zijwand.
// De dekvlakken mogen andere buiten- en binnenlussen bevatten.
P richting(const Lap& l) {
    eis(l.gv==1 && l.p.front().size()==2,"rechte extrusie met twee rijen verwacht");
    P h=l.p[0][1]-l.p[0][0];
    eis(norm(h)>0,"extrusie zonder hoogte");
    for (std::size_t i=0;i<l.p.size();++i) {
        auto& rij=l.p[i];
        eis(norm(rij[1]-rij[0]-h)<1e-11 && l.w[i][0]==l.w[i][1] &&
            std::abs(dot(rij[0]-l.p[0][0],h))<1e-11*norm(h),
            "veranderlijke of scheve extrusie");
    }
    return h;
}
const Veld& mantel(const Lichaam& g) {
    g.toets();
    const Veld* m=nullptr;
    for (auto& v:g.velden) if (v.lap.gu || v.straal) {
        eis(!m && v.volledig && v.zijde[0] && v.zijde[2] && v.zijde[1]==-v.zijde[3],
            "één rondgaande prismamantel verwacht");
        m=&v;
    }
    eis(m && g.holten.empty(),"geen enkelvoudige prismamantel");
    P h=richting(m->lap);
    eis(norm(kruis(h,z))<1e-12 && h.z>0,"opwaartse extrusie verwacht");
    return *m;
}

void trek(Lichaam& g,const Lus& profiel,P h) {
    Lus boven;
    for (auto& k:profiel) {
        auto b=verschuif(k,h);
        boven.push_back(b);
        if (k.g==1) g.vlak({k,lijn(k.p.back(),b.p.back()),keer(b),lijn(b.p.front(),k.p.front())});
        else g.voeg(regel(k,b));
    }
    g.vlak(keer(profiel));
    g.vlak(boven);
}
}

void bewerk_rand(Lichaam& g,const Lichaam& basis,const std::string& keuze,Overgang o) {
    const auto& m=mantel(basis);
    const bool voet=keuze=="voet",gat=m.om;
    eis((gat && keuze=="gat_boven") || (!gat && (voet || keuze=="boven")),
        "randkeuze past niet bij prismamantel");
    auto h=richting(m.lap);
    eis(o.breedte>0 && o.hoogte>0 && o.hoogte<h.z,"overgang past niet op de mantel");
    auto onder=rand(m.lap,0),boven=keer(rand(m.lap,2));
    const P stap=z*(voet?o.hoogte:-o.hoogte);
    auto paar=evenwijdig(g,voet?onder:boven,z,(gat || voet)?o.breedte:-o.breedte);
    auto& randvlak=paar.parallel;
    if (voet) onder=verschuif(onder,stap);
    else boven=verschuif(boven,stap);
    g.voeg(regel(onder,boven),gat);
    g.voeg(overgang(verschuif(paar.basis,stap),paar.basis,randvlak,o),voet || gat);

    const int rib=m.zijde[voet?0:2];
    for (auto& v:basis.velden) if (&v!=&m) {
        std::vector<Lus> gaten;
        Lus buiten;
        bool gewijzigd=false;
        for (std::size_t i=0;i<v.lussen.size();++i) {
            auto& lus=i?gaten.emplace_back():buiten;
            for (int id:v.lussen[i]) {
                if (std::abs(id)==std::abs(rib)) {
                    eis(i==std::size_t(gat || voet),"verkeerde binnen- of buitenlus gekozen");
                    lus.push_back(gat || voet?keer(randvlak):randvlak);
                    gewijzigd=true;
                } else {
                    auto& k=basis.ribben[std::abs(id)-1].kromme;
                    lus.push_back(id>0?k:keer(k));
                }
            }
        }
        if (gewijzigd && (gat || voet)) {
            eis(gaten.size()==1,"meerdere openingen in het raakvlak");
            for (auto& k:buiten) {
                eis(k.g==1,"niet-rechte omtrek van de plaat");
                for (auto p:randvlak.p)
                    eis(kruis(k.p.back()-k.p.front(),p-k.p.front()).z>0,"overgang raakt plaatrand");
            }
        }
        g.vlak(buiten,gaten);
    }
}

void bewerk_hoek(Lichaam& g,P laag,P hoog,int as,int s,int t,Overgang o) {
    // De gekozen rand loopt evenwijdig met de as. De twee tekens
    // kiezen welke van de vier evenwijdige ribben wordt bewerkt.
    const P e[]={{1,0,0},{0,1,0},z};
    eis(as>=0 && as<3 && std::abs(s)==1 && std::abs(t)==1,"ongeldige blokrand");
    P u=e[(as+1)%3]*s,v=e[(as+2)%3]*t,w=kruis(u,v);
    auto maat=[&](P a){return std::abs(dot(hoog-laag,a));};
    P x=u*maat(u),y=v*maat(v),h=w*maat(w);
    eis(hoog.x>laag.x && hoog.y>laag.y && hoog.z>laag.z && o.breedte>0 && o.hoogte>0 &&
        o.breedte<maat(u) && o.hoogte<maat(v),"overgang past niet op de blokrand");
    P p=(laag+hoog-x-y-h)/2,c=p+x+y,a=c-v*o.hoogte,b=c-u*o.breedte;
    trek(g,{lijn(p,p+x),lijn(p+x,a),doorsnede(a,c,b,o),lijn(b,p+y),lijn(p+y,p)},h);
}

void verdik(Lichaam& g,const Lap& l,double d) {
    auto h=richting(l);
    auto k=rand(l,0);
    auto q=evenwijdig(g,k,h/norm(h),d).parallel;
    Lus lus{k,lijn(k.p.back(),q.p.back()),keer(q),lijn(q.p.front(),k.p.front())};
    trek(g,d>0?keer(lus):lus,h);
}

// Bij een ellips ligt de mediale as op de lange as. Na een omslag
// snijdt de binnenparallel zijn spiegelbeeld daar. Zoek op het eerste
// kwart de niet-triviale nul van de korte coördinaat en laat de lus
// aan beide uiteinden weg. De twee stukken krijgen eigen verticale ribben.
void krimp(Lichaam& g,Kromme k,P h,double d) {
    eis(k.g==2 && k.p.size()==9 && k.k==Rij{0,0,0,.25,.25,.5,.5,.75,.75,1,1,1},
        "krimp voorbij de kromming vereist een ellips in vier kwarten");
    const P c=(k.p[0]+k.p[4])/2;
    if (norm(k.p[2]-c)>norm(k.p[0]-c)) {
        auto p=k.p;
        for (int i=0;i<9;++i) k.p[i]=p[(i+2)%8];
    }
    const P x=k.p[0]-c,y=k.p[2]-c;
    const double a=norm(x),b=norm(y);
    eis(d<b && std::abs(dot(x,y))<1e-12*a*b,"krimp laat geen ellipsprisma over");
    const P as[]={x,y,x*(-1),y*(-1),x};
    for (int i=0;i<4;++i)
        eis(norm(k.p[2*i]-c-as[i])<1e-11 && norm(k.p[2*i+1]-c-as[i]-as[i+1])<1e-11 &&
            k.w[2*i]==1 && std::abs(k.w[2*i+1]-std::sqrt(.5))<1e-13,
            "kwadratische boog is geen ellipskwart");
    if (d<b*b/a) {
        trek(g,{evenwijdig(g,k,z,-d).parallel},h);
        return;
    }
    double u=0,v=.25;
    for (int i=0;i<54;++i) {
        double t=(u+v)/2;
        if (dot(verplaats(k,t,z,-d)-c,y)<0) u=t;
        else v=t;
    }
    auto boven=evenwijdig(g,k,z,-d,v,.5-v).parallel;
    auto onder=evenwijdig(g,k,z,-d,.5+v,1-v).parallel;
    trek(g,{boven,onder},h);
}

void offset_prisma(Lichaam& g,const Lichaam& basis,double d) {
    auto& m=mantel(basis);
    eis(basis.velden.size()==3 && !m.om,"offset verwacht een massief prisma");
    const P h=richting(m.lap);
    auto k=rand(m.lap,0);
    if (d<0) {
        eis(h.z+2*d>0,"geen hoogte na krimp");
        krimp(g,verschuif(k,z*(-d)),h+z*(2*d),-d);
        return;
    }
    auto paar=evenwijdig(g,k,z,d);
    auto& a=paar.basis;
    auto& b=paar.parallel;
    // De normaal draait langs beide randen van de mantelnormaal
    // naar de normaal van het bijbehorende dekvlak.
    g.voeg(regel(b,verschuif(b,h)));
    for (int i:{0,1}) {
        P hoek=h*i,vlak=hoek+z*(i?d:-d);
        auto boog=overgang(verschuif(b,hoek),verschuif(b,vlak),verschuif(a,vlak),{d,d});
        g.voeg(boog,!i);
        g.vlak({i?keer(rand(boog,2)):rand(boog,2)});
    }
}

// Op een omwentelingslap ligt de normaal in het meridiaanvlak, ook
// bij de polen via de eenzijdige limiet. Controleer het tensorproduct
// van de aangeleverde lap voordat we de offset in die kaart bepalen.
void offset_omwenteling(Lichaam& g,const Lichaam& basis,double d,bool holte) {
    basis.toets();
    eis(basis.velden.size()==1 && basis.velden.front().volledig,"gesloten omwentelingslap verwacht");
    const auto& l=basis.velden.front().lap;
    auto k=keer(rand(l,3));
    P c=k.p.front();
    c.z=0;
    k=verschuif(k,c*(-1));
    eis(k.p.back().x==0 && k.p.back().y==0,"twee polen op dezelfde as verwacht");
    auto proef=draai(k,0,2*pi);
    eis(proef.ku==l.ku && proef.gu==l.gu,"verwacht cirkelparallellen in vier kwarten");
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<k.p.size();++j)
        eis(norm(proef.p[i][j]+c-l.p[i][j])<1e-10 && std::abs(proef.w[i][j]-l.w[i][j])<1e-12,
            "de NURBS is geen omwentelingslap om z");
    auto q=evenwijdig(g,k,{0,-1,0},d).parallel;
    for (auto p:{&q.p.front(),&q.p.back()}) {
        eis(std::abs(p->x)<1e-10,"offset sluit niet op de as");
        p->x=0;
    }
    auto uit=draai(q,0,2*pi);
    for (auto& rij:uit.p) for (auto& p:rij) p=p+c;
    if (holte) g.holten.push_back(Id(g.velden.size()));
    g.voeg(uit,holte);
}
}

