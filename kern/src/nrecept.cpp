// NURBS-lichamen uit het recept: periodieke splines, extrusies, vrije lappen en hun sneden.
#include "nurbs.h"

namespace wkern::nurbs {
namespace {
// Uniforme periodieke spline. Klem de afzonderlijke intervallen in
// door knoopinvoeging, met de polen cyclisch doorgeteld.
Lus periodiek(const std::vector<P>& p,int g,bool om_z=false) {
    eis((g==2 || g==3) && p.size()>std::size_t(g),"verwacht periodiek profiel van graad 2 of 3");
    eis(p.size()*g<128,"te veel polen voor periodieke lap");
    std::vector<spline11::V> vlak;
    for (auto q:p) {
        eis(om_z ? q.y==0 && q.x>0 : q.z==p[0].z,"profiel niet vlak of op de omwentelingsas");
        vlak.push_back({q.x,om_z?q.z:q.y,0});
    }
    if (g==3) spline11::toets_profiel(vlak);
    else {
        // Bij een strikt convexe stuurveelhoek doorloopt de raaklijn
        // van de kwadratische stukken alle richtingen precies eenmaal.
        for (std::size_t i=0;i<vlak.size();++i) {
            auto a=vlak[i],d=vlak[(i+1)%vlak.size()]-a;
            for (std::size_t j=2;j<vlak.size();++j)
                eis(kruis(d,vlak[(i+j)%vlak.size()]-a).z>0,"niet-convex of verkeerd gericht profiel");
        }
    }
    Lus l;
    for (std::size_t i=0;i<p.size();++i) {
        P a=p[i],b=p[(i+1)%p.size()],c=p[(i+2)%p.size()],d=p[(i+3)%p.size()];
        if (g==2) l.push_back(bezier({(a+b)/2,b,(b+c)/2}));
        else l.push_back(bezier({(a+b*4+c)/6,(b*2+c)/3,(b+c*2)/3,(b+c*4+d)/6}));
    }
    return {keten(l)};
}
void trek(Lichaam& g,const Lus& profiel,P d) {
    Lus boven;
    for (auto k:profiel) {
        auto q=k;
        for (auto& p:q.p) p=p+d;
        g.voeg(regel(k,q));
        boven.push_back(q);
    }
    g.vlak(keer(profiel));
    g.vlak(boven);
}
void sluit_mantel(Lichaam& g,const Lap& l) {
    g.voeg(l);
    auto zijde=g.velden.back().zijde;
    for (int i:{0,2}) if (zijde[i]) {
        auto k=rand(l,i);
        eis(norm(k.p.front()-k.p.back())<1e-9,"mantel is niet rondgaand");
        g.vlak({keer(k)});
    }
}
}
Lichaam maak(const spline11::Opdracht& o) {
    Lichaam g;
    const auto& r=o.maten;
    if (o.soort=="loft" || o.soort=="normaal") geleiden(g,o);
    else if (o.soort=="prisma") {
        eis(r.size()==2 && r.count("periodiek3") && r.count("hoogte"),"periodiek profiel en hoogte verwacht");
        auto& a=r.at("periodiek3");
        auto& h=r.at("hoogte");
        eis(a.size()%2==0 && h.size()==1 && h[0]>0,"ongeldig profiel of hoogte");
        std::vector<P> p;
        for (std::size_t i=0;i<a.size();i+=2) p.push_back({a[i],a[i+1],0});
        trek(g,periodiek(p,3),{0,0,h[0]});
    } else {
        bool b=r.count("bezier_xz")!=0;
        eis(o.soort=="draai_z" && (b || (r.count("bspline2_xz") && r.count("knopen"))) &&
            r.size()==(b?1u:2u)+r.count("gewichten"),"onbekend profiel van omwenteling");
        auto& a=r.at(b?"bezier_xz":"bspline2_xz");
        eis(a.size()%2==0 && a.size()>=4,"onvolledig meridiaanprofiel");
        std::vector<P> p;
        for (std::size_t i=0;i<a.size();i+=2) p.push_back({a[i],0,a[i+1]});
        auto w=r.count("gewichten")?r.at("gewichten"):Rij(p.size(),1);
        auto k=b?bezier(p,w):Kromme{2,r.at("knopen"),p,w};
        sluit_mantel(g,draai(k,0,2*pi));
    }
    return g;
}

namespace {
using W=parameters::W;
double getal(const W& w) {
    eis(w.soort=='#',"maat ontbreekt");
    const double x=std::stod(w.s);
    eis(std::isfinite(x),"ongeldige maat");
    return x;
}
P punt(const W& w) {
    eis(w.a.size()==3,"drie maten verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}
Lap oppervlak(const W& w,bool vul=false) {
    std::string s;
    parameters::schrijf(w,s);
    return lees_oppervlak(s,vul);
}
bool is(const W& w,const char* naam,std::size_t n) {
    return w.a.size()==n && w.a.front().s==naam;
}
Overgang overgang(const W& op) {
    auto& a=op.a;
    double r=getal(a[2]);
    Overgang o{r,r};
    if (is(op,"afschuin",3)) o.soort=Overgang::lijnstuk;
    else if (is(op,"afrond",4)) o.hoogte=getal(a[3]);
    else if (is(op,"conisch",4)) {o.soort=Overgang::conisch; o.rho=getal(a[3]);}
    else if (is(op,"g2",3)) o.soort=Overgang::g2;
    else eis(is(op,"afrond",3),"onbekende randovergang");
    return o;
}

bool bewerking(Lichaam& g,const W& recept) {
    const auto& ops=recept.a;
    if (ops.size()<3) return false;
    auto& eerste=ops[1];
    auto& op=ops.back();
    if (is(eerste,"plaat",2) && ops.size()==3 && is(op,"verdik",2)) {
        verdik(g,oppervlak(eerste.a[1]),getal(op.a[1]));
        return true;
    }
    if (op.a.size()>=3 && (op.a[0].s=="afrond" || op.a[0].s=="afschuin" ||
                           op.a[0].s=="conisch" || op.a[0].s=="g2")) {
        auto& keuze=op.a[1];
        auto o=overgang(op);
        if (is(keuze,"blokrand",4)) {
            eis(ops.size()==3 && is(eerste,"basis",2) && is(eerste.a[1],"box",3),"blok verwacht");
            auto p=punt(eerste.a[1].a[1]),q=p+punt(eerste.a[1].a[2]);
            const auto& as=keuze.a[1].s;
            double s=getal(keuze.a[2]),t=getal(keuze.a[3]);
            eis(std::abs(s)==1 && std::abs(t)==1,"ongeldige randtekens");
            bewerk_hoek(g,p,q,as=="x"?0:as=="y"?1:as=="z"?2:-1,int(s),int(t),o);
        } else {
            W voor=recept;
            voor.a.pop_back();
            bewerk_rand(g,maak(voor),keuze.s,o);
        }
        return true;
    }
    if (!is(op,"offset",2) && !is(op,"shell",2)) return false;
    const bool shell=is(op,"shell",2);
    double d=getal(op.a[1]);
    eis(shell?d>0:d!=0,"ongeldige wanddikte of offsetafstand");
    W voor=recept;
    voor.a.pop_back();
    auto basis=maak(voor);
    if (shell) {
        g=basis;
        offset_omwenteling(g,basis,-d,true);
    } else if (basis.velden.size()==1) offset_omwenteling(g,basis,d);
    else offset_prisma(g,basis,d);
    return true;
}
// De tekens van de homogene afstanden tot het vlak begrenzen
// de hele lap. Halveer bij twijfel per rij met de Casteljau.
bool niet_negatief(Rij a,int diepte) {
    constexpr double eps=1e-12;
    if (*std::min_element(a.begin(),a.end())>=-eps) return true;
    if (a.front()<-eps || a.back()<-eps || !diepte) return false;
    Rij b{a.front()};
    for (int n=int(a.size())-1;n>0;--n) {
        for (int i=0;i<n;++i) a[i]=(a[i]+a[i+1])*.5;
        b.push_back(a.front());
    }
    return niet_negatief(a,diepte-1) && niet_negatief(b,diepte-1);
}
bool onder(const Lap& l,P vlak) {
    for (std::size_t i=0;i<l.p.size();++i) {
        Rij h;
        for (std::size_t j=0;j<l.p[i].size();++j) {
            P p=l.p[i][j];
            h.push_back(l.w[i][j]*(vlak.x+vlak.y*p.x+vlak.z*p.y-p.z));
        }
        if (!niet_negatief(h,h.size()==std::size_t(l.gv+1)?24:0)) return false;
    }
    return true;
}
void tot_vloer(Lichaam& g,const Lap& l,double z) {
    // Gescheiden, stijgende coördinaten en productgewichten
    // maken de projectie op het grondvlak bijectief.
    for (std::size_t i=0;i<l.p.size();++i) for (std::size_t j=0;j<l.p[i].size();++j) {
        P p=l.p[i][j];
        eis(p.z>z && std::abs(p.x-l.p[i][0].x)<1e-11 && std::abs(p.y-l.p[0][j].y)<1e-11 &&
            (!i || p.x>l.p[i-1][j].x) && (!j || p.y>l.p[i][j-1].y) &&
            std::abs(l.w[i][j]*l.w[0][0]-l.w[i][0]*l.w[0][j])<1e-11,
            "dak vraagt een stijgende rechthoekige projectie boven de vloer");
    }
    g.voeg(l);
    Lus vloer;
    for (int i=0;i<4;++i) {
        auto k=rand(l,i);
        P a=k.p.front(),b=k.p.back(),p{a.x,a.y,z},q{b.x,b.y,z};
        vloer.push_back(lijn(p,q));
        g.vlak({vloer.back(),lijn(q,b),keer(k),lijn(a,p)});
    }
    g.vlak(keer(vloer));
}
void dakrecept(Lichaam& g,const std::vector<W>& ops) {
    auto l=oppervlak(ops[1].a[1]);
    double z=getal(ops[1].a[2]);
    std::size_t i=2;
    if (ops.size()>i && is(ops[i],"trim_vanaf",3)) {
        l=deel(l,getal(ops[i].a[1]),getal(ops[i].a[2]));
        ++i;
    }
    if (ops.size()==i) {
        tot_vloer(g,l,z);
        return;
    }
    if (ops.size()==i+1 && is(ops[i],"afrond",3)) {
        double rand=getal(ops[i].a[1]);
        eis(rand>=0 && rand<4 && int(rand)==rand,"randnummer van 0 tot 3 verwacht");
        rol_dak(g,l,z,int(rand),getal(ops[i].a[2]));
        return;
    }
    eis(ops[i].a.size()==2,"onvolledige bewerking op dak");
    const auto& op=ops[i].a[0].s;
    const auto& w=ops[i].a[1];
    auto x=[&](int j){return getal(w.a.at(j));};
    if (op=="snij" && is(w,"binnen_cirkel",4)) {
        eis(ops.size()<=i+2 && x(3)>0,"verwacht buitencilinder en eventueel een gat");
        double gat=0;
        if (ops.size()==i+2) {
            auto& o=ops.back();
            if (is(o,"snij",2) && is(o.a[1],"onder_vlak",4)) {
                auto& h=o.a[1].a;
                snij_radiaal_onder(g,l,{x(1),x(2),z},x(3),{getal(h[1]),getal(h[2]),getal(h[3])});
                return;
            }
            eis(is(o,"min",2) && is(o.a[1],"binnen_cirkel",4),"alleen een cilindrische boring");
            auto& a=o.a[1].a;
            gat=getal(a[3]);
            eis(gat>0 && getal(a[1])==x(1) && getal(a[2])==x(2),"boring moet concentrisch zijn");
        }
        begrens_radiaal(g,l,{x(1),x(2),z},x(3),gat);
        return;
    }
    eis(ops.size()==i+1,"extra bewerking na daktrim");
    if (op=="snij" && is(w,"onder_vlak",4)) {
        if (onder(l,{x(1),x(2),x(3)})) tot_vloer(g,l,z);
        else {
            eis(z==0,"vlaksnede vereist vloer op z=0");
            snij_onder_vlak(g,l,{x(1),x(2),x(3)});
        }
    } else if (op=="min" && is(w,"blok",3) && z==0)
        trek_blok_af(g,l,punt(w.a[1]),punt(w.a[2]));
    else if (op=="min" && is(w,"cilinder",6) && z==0)
        trek_cilinder_af(g,l,{x(1),x(2),x(4)},x(3),x(5));
    else if (op=="snij" && is(w,"kopie_draai_z",2)) kruis_daken(g,l,x(1),z);
    else if (op=="plus" && is(w,"vloer",3)) verenig_platen(g,l,oppervlak(w.a[1]),z,x(2));
    else throw NietOndersteund("onbekende snede of vereniging van dakvlakken");
}
}
Lichaam maak(const W& recept) {
    auto& ops=recept.a;
    eis(ops.size()>=2 && is(ops[0],"nurbs",1),"NURBS-bewerking ontbreekt");
    auto& eerste=ops[1];
    Lichaam g;
    if (ops.size()>2 && (is(ops.back(),"schaal",2) || is(ops.back(),"schaal",3))) {
        W voor=recept;
        voor.a.pop_back();
        g=maak(voor);
        const auto& s=ops.back().a;
        g.schaal(getal(s[1]),s.size()==3?punt(s[2]):P{});
        return g;
    }
    if (is(eerste,"basis",2) && is(eerste.a[1],"box",3) && is(ops.back(),"offset",2)) {
        const auto& b=eerste.a[1].a;
        const P p=punt(b[1]),q=p+punt(b[2]);
        const double d=getal(ops.back().a[1]);
        eis(p.x<q.x && p.y<q.y && p.z<q.z,"ongeldig blok");
        if (ops.size()==3) offset_blok(g,p,q,d);
        else if (ops.size()==4 && is(ops[2],"min",2) && is(ops[2].a[1],"cilinder",6)) {
            const auto& c=ops[2].a[1].a;
            eis(getal(c[3])>0 && getal(c[4])<=p.z && getal(c[5])>=q.z,"doorlopende boring verwacht");
            offset_blok(g,p,q,d,{getal(c[1]),getal(c[2]),0},getal(c[3]));
        } else if (ops.size()==4 && is(ops[2],"min",2) && is(ops[2].a[1],"ellipsoide",3)) {
            auto& e=ops[2].a[1].a;
            P c=punt(e[1]),r=punt(e[2]);
            double marge=std::min({c.x-p.x-r.x,c.y-p.y-r.y,c.z-p.z-r.z,
                                   q.x-c.x-r.x,q.y-c.y-r.y,q.z-c.z-r.z});
            eis(marge>std::max(0.,-2*d),"gesloten holte bereikt blokrand");
            W gat=recept;
            gat.a.resize(2);
            gat.a[1].a[1]=ops[2].a[1];
            offset_blok(g,p,q,d);
            offset_omwenteling(g,maak(gat),-d,true);
        } else throw NietOndersteund("onbekende blokoffset");
        return g;
    }
    if (verbinden(g,recept) || lossend(g,recept)) return g;
    if (is(eerste,"dak",3)) dakrecept(g,ops);
    else if (bewerking(g,recept) || kwadriek(g,recept)) return g;
    else if (ops.size()==3 && is(eerste,"coons",2) && is(ops[2],"sluit_tot",2))
        tot_vloer(g,oppervlak(eerste.a[1],true),getal(ops[2].a[1]));
    else if (ops.size()==3 && is(eerste,"periodiek",2)) {
        const auto& a=eerste.a[1].a;
        eis(a.size()==3,"graad, uniforme knopen en polen verwacht");
        std::vector<P> p;
        for (auto& t:a[2].a) p.push_back(punt(t));
        auto& k=a[1].a;
        double graad=getal(a[0]);
        eis((graad==2 || graad==3) && k.size()==p.size()+2*int(graad)+1,"ongeldige periodieke knopen");
        double stap=getal(k[1])-getal(k[0]);
        for (std::size_t i=1;i<k.size();++i)
            eis(stap>0 && getal(k[i])-getal(k[i-1])==stap,"ongelijke periodieke knoopafstanden");
        auto l=periodiek(p,int(graad),is(ops[2],"draai_z",2));
        if (is(ops[2],"extrusie_z",2) && getal(ops[2].a[1])>0) trek(g,l,{0,0,getal(ops[2].a[1])});
        else if (is(ops[2],"draai_z",2) && getal(ops[2].a[1])==360) g.voeg(draai(l.front(),0,2*pi));
        else throw NietOndersteund("positieve extrusie of volledige omwenteling verwacht");
    } else if (is(eerste,"sluit",2) && ops.size()==2) sluit_mantel(g,oppervlak(eerste.a[1]));
    else if (is(eerste,"sluit",2) && ops.size()==3 && is(ops[2],"snij",2) &&
             is(ops[2].a[1],"kopie_verplaats",4)) {
        auto& d=ops[2].a[1].a;
        snij_ronde_lappen(g,oppervlak(eerste.a[1]),{getal(d[1]),getal(d[2]),getal(d[3])});
    } else if (is(eerste,"basis",2) && is(eerste.a[1],"cilinder",6) &&
               ops.size()==3 && is(ops[2],"plus",2) && is(ops[2].a[1],"tussen_mantels",3)) {
        auto& ring=ops[2].a[1].a;
        eis(is(ring[2],"cilinder",6),"cilindrische buitenmantel verwacht");
        auto& a=eerste.a[1].a;
        auto& b=ring[2].a;
        auto basis=[](const std::vector<W>& k){return P{getal(k[1]),getal(k[2]),getal(k[4])};};
        verenig_coaxiaal(g,basis(a),getal(a[3]),getal(a[5]),oppervlak(ring[1]),
                        basis(b),getal(b[3]),getal(b[5]));
    } else throw NietOndersteund("onbekende NURBS-bewerking");
    return g;
}
}
