// Kwadrieken als NURBS-lappen: regelvlakken, omwentelingen van kegelsneden, torussen en hun sneden.
#include "nurbs.h"
#include "draairand.h"
#include "wis.h"

namespace wkern::nurbs {
namespace {
using draairand::Kegelsnede;
using parameters::W;

double getal(const W& w) {
    eis(w.soort=='#',"getal verwacht bij kwadriek");
    const double x=std::stod(w.s);
    eis(std::isfinite(x),"niet-eindige parameter bij kwadriek");
    return x;
}
P vector3(const W& w) {
    eis(w.a.size()==3,"kwadriek verwacht drie coördinaten");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}

// Beide randen tegen de klok in gezien vanaf +z, ook bij een binnenwand.
struct Randen { Lus onder,boven; };
void sluit(Lichaam& l,const Randen& r) {
    if (!r.onder.empty()) l.vlak(keer(r.onder));
    if (!r.boven.empty()) l.vlak(r.boven);
}
// Regelvlak tussen ellipsen, eventueel relatief gedraaid. Gelijke
// gewichten in de twee rijen geven rechte beschrijvenden bij vaste u.
Randen regelmantel(Lichaam& l,P c,double a,double b,double h,double hoek,bool gat=false) {
    eis(a>0 && b>0 && h>0,"ellipsprisma met niet-positieve afmeting");
    eis(std::abs(wis::cos(hoek/2))>1e-10,"regeloppervlak knijpt dicht op zijn as");
    const double cs=wis::cos(hoek),sn=wis::sin(hoek);
    const P as[]={{a,0,0},{0,b,0},{-a,0,0},{0,-b,0},{a,0,0}};
    Lus bogen;
    for (int i=0;i<4;++i) {
        const P p=as[i],q=as[i+1];
        bogen.push_back(bezier({c+p,c+(p+q),c+q},{1,std::sqrt(.5),1}));
    }
    auto onder=keten(bogen),boven=onder;
    for (auto& t:boven.p) {
        P d=t-c;
        t=c+P{cs*d.x-sn*d.y,sn*d.x+cs*d.y,h};
    }
    l.voeg(regel(onder,boven),gat);
    return {{onder},{boven}};
}

// Omwenteling van een georiënteerde meridiaan van onder naar boven.
// Twee verschillende radiale schalen geven elliptische parallellen.
Randen wentel(Lichaam& l,const Kromme& k,P c={},double sx=1,double sy=1) {
    Randen r;
    Lap lap=draai(k,0,2*pi);
    for (auto& rij:lap.p) for (auto& p:rij) p=c+P{sx*p.x,sy*p.y,p.z};
    l.voeg(lap);
    if (k.p.front().x>0) r.onder.push_back(rand(lap,0));
    if (k.p.back().x>0) r.boven.push_back(keer(rand(lap,2)));
    return r;
}

double kwadraat(Kegelsnede s,double z) { return (s.a*z+s.b)*z+s.c; }
double straal(Kegelsnede s,double z) {
    const double f=kwadraat(s,z);
    const double tol=8e-15*(std::abs(s.a*z*z)+std::abs(s.b*z)+std::abs(s.c));
    eis(f>=-tol,"meridiaan buiten het reële deel van de kwadriek");
    return f<=tol?0:std::sqrt(f);
}

// Een kegelsnede in het (r,z)-vlak als rationale kwadratische Bézier.
// Bij een middelpunt (0,m) is de polaire vorm r₁r₂ - a(z₁-m)(z₂-m).
// Genormeerd door f(m) geeft die de cos of cosh van de hoek tussen
// de eindpunten. Het halve-hoekgewicht bepaalt hun raaklijnsnijpunt.
Kromme meridiaan(Kegelsnede s) {
    if (s.a<0) {
        const double m=-s.b/(2*s.a);
        if (m>s.u && m<s.v)
            return keten({meridiaan({s.u,m,s.a,s.b,s.c}),meridiaan({m,s.v,s.a,s.b,s.c})});
    }
    const P p{straal(s,s.u),0,s.u},q{straal(s,s.v),0,s.v};
    eis(p.x+q.x>0,"kegelsnede met twee polen eerst splitsen");
    if (s.a==0) {
        if (s.b==0) return lijn(p,q);
        return bezier({p,{(p.x+q.x)/2,0,s.u+(s.v-s.u)*p.x/(p.x+q.x)},q});
    }
    const double m=-s.b/(2*s.a),f=kwadraat(s,m);
    if (f==0) return lijn(p,q);
    const double t=1+(p.x*q.x-s.a*(s.u-m)*(s.v-m))/f;
    eis(t>0,"kegelsnede loopt voorbij de asymptoot");
    return bezier({p,{(p.x+q.x)/t,0,m+((s.u-m)+(s.v-m))/t},q},{1,std::sqrt(t/2),1});
}

// Booleans tussen coaxiale kwadrieken komen uit de meridiaan van
// draairand. Een sprong in de straal laat een vlakke ring over.
void omwenteling(Lichaam& l,const std::vector<Kegelsnede>& stukken) {
    Lus vorige;
    double r=0,z=0;
    bool eerste=true;
    auto voeg=[&](Kegelsnede s) {
        auto k=wentel(l,meridiaan(s));
        const double onder=straal(s,s.u);
        eis(eerste || (z==s.u && r>0 && onder>0),"losse kwadrieken vormen geen enkele schil");
        if (eerste && onder>0) l.vlak(keer(k.onder));
        else if (r>onder+1e-10) l.vlak(vorige,{keer(k.onder)});
        else if (r<onder-1e-10) l.vlak(keer(k.onder),{vorige});
        vorige=k.boven;
        r=straal(s,s.v);
        z=s.v;
        eerste=false;
    };
    for (auto s:stukken) voeg(s);
    if (!vorige.empty()) l.vlak(vorige);
}

void ellipsoide(Lichaam& l,P c,P as,double onder) {
    eis(as.x>0 && as.y>0 && as.z>0,"niet-positieve halfas");
    const double v=std::max(-1.,(onder-c.z)/as.z);
    eis(v<1,"halfruimte laat geen ellipsoïde over");
    auto k=meridiaan({v,1,-1,0,1});
    for (P& p:k.p) p.z*=as.z;
    const auto r=wentel(l,k,c,as.x,as.y);
    if (!r.onder.empty()) l.vlak(keer(r.onder));
}

struct Blok {
    P p,q;
    void muren(Lichaam& l,const std::vector<Lus>& onder,const std::vector<Lus>& boven) const {
        const P h{0,0,q.z-p.z};
        const P hoek[]={p,{q.x,p.y,p.z},{q.x,q.y,p.z},{p.x,q.y,p.z},p};
        Lus a,b;
        for (int i=0;i<4;++i) {
            const P u=hoek[i],v=hoek[i+1];
            a.push_back(lijn(u,v));
            b.push_back(lijn(u+h,v+h));
            l.vlak({a.back(),lijn(v,v+h),keer(b.back()),lijn(u+h,u)});
        }
        l.vlak(keer(a),onder);
        l.vlak(b,boven);
    }
    void doorboren(Lichaam& l,P m,double x,double y,double h) const {
        eis(m.z<=p.z && m.z+h>=q.z,"blinde elliptische boring");
        eis(m.x-x>p.x && m.y-y>p.y && m.x+x<q.x && m.y+y<q.y,"ellips raakt de zijwand");
        auto r=regelmantel(l,{m.x,m.y,p.z},x,y,q.z-p.z,0,true);
        muren(l,{r.onder},{keer(r.boven)});
    }
    // Als alle doorsneden in het gemeenschappelijke hoogte-interval
    // binnen de rechthoek vallen, ligt de snijlus op de bovenkant.
    void verenig(Lichaam& l,Kegelsnede s) const {
        eis(s.u>=p.z && s.u<q.z && s.v>q.z,"kwadriek moet uit de bovenkant van het blok steken");
        const double speling=std::min({-p.x,-p.y,q.x,q.y});
        double maximum=std::max(kwadraat(s,s.u),kwadraat(s,q.z));
        if (s.a<0) maximum=std::max(maximum,kwadraat(s,std::clamp(-s.b/(2*s.a),s.u,q.z)));
        eis(speling>0 && maximum<speling*speling,"kwadriek raakt de zijwand van het blok");
        s.u=q.z;
        eis(straal(s,s.u)>0,"kwadriek raakt het blok slechts in een punt");
        auto r=wentel(l,meridiaan(s));
        muren(l,{},{keer(r.onder)});
        if (!r.boven.empty()) l.vlak(r.boven);
    }
};

// Torus als omwenteling van een cirkel in het meridiaanvlak, vanaf
// het binnenste punt zodat een eventuele pool op een laprand ligt.
void ring(Lichaam& l,P c,double R,double r) {
    eis(R>=r && r>0,"omwentelingscirkel snijdt de as");
    const P as[]={{-r,0,0},{0,0,-r},{r,0,0},{0,0,r},{-r,0,0}};
    const P m{R,0,0};
    Lus bogen;
    for (int i=0;i<4;++i)
        bogen.push_back(bezier({m+as[i],m+(as[i]+as[i+1]),m+as[i+1]},{1,std::sqrt(.5),1}));
    if (R==r) {
        // De twee polen vallen op hetzelfde ruimtelijke punt.
        // Splits de kaart aan de buitenomtrek zodat een projectie
        // van een trimrand steeds één pool per drager ontmoet.
        wentel(l,keten({bogen[0],bogen[1]}),c);
        wentel(l,keten({bogen[2],bogen[3]}),c);
    } else wentel(l,keten(bogen),c);
}

// Snij een ringtorus met een bitangent vlak door het middelpunt.
// In de lokale basis is de voorwaarde d z <= r x, d² = R²-r².
// Zet θ=α+β en t=α-β. De buiscirkel krijgt de rationale parameter
// ρ=d²/(R-r sin t), z=-r d cos t/(R-r sin t). De snede wordt zo
// cos t + cos θ = 2 cos α cos β >= 0. Het hele bewaarde deel heeft
// dus een rechthoekige kaart |α|,|β| <= π/2. Na de optelformules
// zijn de homogene coördinaten bilineair in de twee cirkeltripletten.
void bitangent(Lichaam& l,P c,double R,double r,P normaal,double peil) {
    const double q=wis::hypot(normaal.x,normaal.y),g=norm(normaal);
    eis(R>r && r>0 && q>0 && std::abs(dot(c,normaal)-peil)<1e-10*g &&
        std::abs(q*R-r*g)<1e-12*R*g,"torussnede vereist een bitangent vlak");
    const P x={-normaal.x/q,-normaal.y/q,0},z={0,0,normaal.z>0?1.:-1.},y=kruis(z,x);
    const double d=std::sqrt((R-r)*(R+r));
    int n=2; // extra knopen houden de gewichten ook bij een kleine opening positief
    while (wis::cos(pi/n)<r/R) {
        eis(n<32,"torusopening te klein voor de bitangente kaart");
        n*=2;
    }
    auto pool=[&](int i) {
        double hoek=pi*(double(i)/(2*n)-.5);
        return P{wis::cos(hoek),wis::sin(hoek),i%2?wis::cos(pi/(2*n)):1.};
    };
    auto knopen=[](int m) {
        Rij k{0,0,0};
        for (int i=1;i<=m;++i) k.insert(k.end(),2,double(i)/m);
        k.push_back(1);
        return k;
    };
    // De overstaande hoeken vallen per paar samen in de twee
    // raakpunten. Splits langs beide middellijnen, zodat elke
    // afzonderlijke lap slechts één raakpunt op de rand heeft.
    Lus randen[4];
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        Lap s{2,2,knopen(n/2),knopen(n/2),{},{}};
        for (int u=0;u<=n;++u) {
            s.p.emplace_back();
            s.w.emplace_back();
            const P a=pool(i*n+u);
            for (int v=0;v<=n;++v) {
                const P b=pool(j*n+v);
                const double w=R*a.z*b.z-r*(a.y*b.x-a.x*b.y);
                const P radiaal=x*(a.x*b.x-a.y*b.y)+y*(a.y*b.x+a.x*b.y);
                s.p.back().push_back(c+(radiaal*d-z*(r*(a.x*b.x+a.y*b.y)))*(d/w));
                s.w.back().push_back(w/R);
            }
        }
        l.voeg(s,true);
        if (j==0) randen[0].push_back(rand(s,0));
        if (i==1) randen[1].push_back(rand(s,1));
        if (j==1) randen[2].insert(randen[2].begin(),rand(s,2));
        if (i==0) randen[3].insert(randen[3].begin(),rand(s,3));
    }
    for (int i:{0,1}) {
        auto& boog=randen[i];
        auto& terug=randen[3-i];
        boog.insert(boog.end(),terug.begin(),terug.end());
        l.vlak(boog);
    }
}

std::vector<Kegelsnede> profiel(const W& ops,std::size_t begin) {
    W stappen;
    stappen.soort='[';
    stappen.a.assign(ops.a.begin()+begin,ops.a.end());
    stappen.a.front().a.front().s="basis";
    // Horizontale halfvlakken knippen de hoogte-intervallen van
    // de resulterende meridiaan. Alleen eindsneden commuteren hier.
    double laag=-INFINITY,hoog=INFINITY;
    while (stappen.a.size()>1) {
        const auto& op=stappen.a.back().a;
        if (op.size()!=2 || op[0].s!="snij" || op[1].a.size()!=2) break;
        const auto& vlak=op[1].a;
        if (vlak[0].s=="onder") hoog=std::min(hoog,getal(vlak[1]));
        else if (vlak[0].s=="boven") laag=std::max(laag,getal(vlak[1]));
        else break;
        stappen.a.pop_back();
    }
    std::string tekst;
    parameters::schrijf(stappen,tekst);
    std::vector<Kegelsnede> uit;
    for (auto s:draairand::profiel_kwadriek(tekst)) {
        s.u=std::max(s.u,laag);
        s.v=std::min(s.v,hoog);
        if (s.u<s.v) uit.push_back(s);
    }
    eis(!uit.empty(),"halfruimte laat geen deel van de kwadriek over");
    return uit;
}
}

bool kwadriek(Lichaam& l,const W& ops) {
    if (ops.a.size()<2 || ops.a[1].a.size()!=2 || ops.a[1].a[0].s!="basis") return false;
    const auto& b=ops.a[1].a[1].a;
    if (b.empty()) return false;
    const auto& soort=b[0].s;
    const bool enkel=ops.a.size()==2;
    const auto tweede=[&](const std::string& bewerking,const std::string& vorm) {
        return ops.a.size()==3 && ops.a[2].a.size()==2 && ops.a[2].a[0].s==bewerking &&
               !ops.a[2].a[1].a.empty() && ops.a[2].a[1].a[0].s==vorm;
    };
    if (soort=="kwadriek") {
        omwenteling(l,profiel(ops,1));
    } else if (soort=="regelvlak" && enkel && b.size()==5) {
        const double r=getal(b[1]),u=getal(b[2]),v=getal(b[3]);
        sluit(l,regelmantel(l,{0,0,u},r,r,v-u,getal(b[4])*pi/180));
    } else if (soort=="ellipsoide" && b.size()==3 && (enkel || tweede("snij","boven"))) {
        const P c=vector3(b[1]),as=vector3(b[2]);
        ellipsoide(l,c,as,enkel?c.z-as.z:getal(ops.a[2].a[1].a.at(1)));
    } else if (soort=="cilinder" && enkel && b.size()==6) {
        double r=getal(b[3]),z=getal(b[4]);
        sluit(l,regelmantel(l,{getal(b[1]),getal(b[2]),z},r,r,getal(b[5])-z,0));
    } else if (soort=="ellipsprisma" && enkel && b.size()==4 && b[2].a.size()==2) {
        sluit(l,regelmantel(l,vector3(b[1]),getal(b[2].a[0]),getal(b[2].a[1]),getal(b[3]),0));
    } else if (soort=="box" && b.size()==3) {
        const P p=vector3(b[1]),h=vector3(b[2]);
        eis(h.x>0 && h.y>0 && h.z>0,"blok met niet-positieve afmeting");
        const Blok blok{p,p+h};
        if (tweede("min","ellipsprisma")) {
            const auto& e=ops.a[2].a[1].a;
            eis(e.size()==4 && e[2].a.size()==2,"ellipsprisma verwacht ligging, halfassen en hoogte");
            blok.doorboren(l,vector3(e[1]),getal(e[2].a[0]),getal(e[2].a[1]),getal(e[3]));
        } else if (tweede("plus","ellipsprisma")) {
            const auto& e=ops.a[2].a[1].a;
            eis(e.size()==4 && e[2].a.size()==2,"ellipsprisma verwacht ligging, halfassen en hoogte");
            auto c=vector3(e[1]),q=p+h;
            double a=getal(e[2].a[0]),bov=getal(e[2].a[1]);
            eis(c.z>=p.z && c.z<=q.z && c.x-a>p.x && c.x+a<q.x && c.y-bov>p.y && c.y+bov<q.y,
                "ellipsprisma sluit niet aan binnen de plaat");
            auto r=regelmantel(l,{c.x,c.y,q.z},a,bov,c.z+getal(e[3])-q.z,0);
            blok.muren(l,{},{keer(r.onder)});
            l.vlak(r.boven);
        } else if (tweede("plus","kwadriek")) {
            const auto s=profiel(ops,2);
            eis(s.size()==1,"blok met meer dan één kwadrieksegment");
            blok.verenig(l,s.front());
        } else return false;
    } else if (soort=="torus" && b.size()>=4) {
        const P c=vector3(b[1]);
        const double R=getal(b[2]),r=getal(b[3]);
        eis(b.size()==4 || (b.size()==6 && getal(b[5])-getal(b[4])==360),"geen volledige torus");
        if (enkel) ring(l,c,R,r);
        else if (tweede("snij","halfruimte")) {
            const auto& e=ops.a[2].a[1].a;
            eis(e.size()==3,"halfruimte verwacht normaal en peil");
            bitangent(l,c,R,r,vector3(e[1]),getal(e[2]));
        } else return false;
    } else return false;
    return true;
}
}
