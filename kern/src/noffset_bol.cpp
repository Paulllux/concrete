// Offset van een bol lichaam (route "rond"): het lichaam gegroeid met d > 0, de verzameling van alle
// punten binnen d van het lichaam (Minkowskisom met een bol), als B-rep met exacte dragers.
//
// Een lichaam is hier bol als elke ribbe bol is (de twee vlakken maken een hoek kleiner dan 180 graden
// naar buiten) of rakend (beide vlakken hebben langs de hele ribbe dezelfde normaal), en elk vlak naar
// buiten bol is. Dan snijdt niets van de offset iets anders af en volgt zijn opbouw uit die van het
// lichaam:
//
// - elk vlak schuift over d langs zijn uitwendige normaal naar de evenwijdige drager: een vlak blijft een
//   vlak, een bol een bol om hetzelfde middelpunt (straal r + d), een cilinder, kegel of torus dezelfde
//   soort om dezelfde as (een torus: buisstraal r + d, ook een spiltorus);
// - zijn randen verschuiven mee: q -> q + d n(q). Een cirkel die op een cirkel valt (een bol schaalt om
//   zijn middelpunt, een meridiaan of parallel van een omwentelingsvlak blijft er een) wordt exact een
//   cirkel; anders een B-spline binnen 1e-10 van de maat (de fout telt in de afwijking);
// - een bolle ribbe wordt een buis met straal d om de ribbe: een torus om een cirkelboog, een cilinder om
//   een lijn; zijn eindranden zijn meridianen in het vlak loodrecht op de ribbe;
// - een hoekpunt waar de normaal springt, wordt een stuk van de bol met straal d om dat punt: begrensd
//   door de eindranden van de buizen en, waar een vlak er een top heeft (de punt van een kegel of van een
//   spiltorus), door de verschoven top: een cirkel om de as van dat vlak.
//
// Een holle ribbe (offset met snijden en trimmen), een deels rakende ribbe of een B-splinevlak weigert de
// kern met de reden.
#include "noffset.h"
#include "kern.h"
#include <algorithm>
#include <cmath>
#include <map>
#include "wis.h"

namespace wkern::noffset {
namespace {
using rolbal::Romp;
using rolbal::Stuk;
using rolbal::Drager;
using Kromme=nurbs::Kromme;
using vrij11::norm;
using vrij11::dot;
using vrij11::kruis;
using P=vrij11::P;

P een(P a) { double l=norm(a); eis(l>0,"offset: nulrichting"); return a/l; }
using Rolbal_vlak=rolbal::Vlak;

struct Bol {
    const Romp& r;
    const double d;
    double maat=1;
    std::vector<std::array<int,2>> vlakken_van; // per ribbe: vlak dat haar volgt (+), vlak ertegenin (-)
    std::vector<char> soort;                    // per ribbe: 'r' rakend, 'b' bol
    std::vector<std::array<Kromme,2>> verschoven;
    double afwijking=0;

    Bol(const Romp& romp,double afstand):r(romp),d(afstand) {
        for (auto& p:r.punten) maat=std::max({maat,std::abs(p.x),std::abs(p.y),std::abs(p.z)});
    }

    // Uitwendige normaal van vlak f in q; de hint kiest de richting op een as (de top van een vlak).
    P normaal(int f,P q,P hint) const {
        const auto& v=r.vlakken[f];
        P n;
        v.d.voet(q,n,hint);
        return v.zin?n:n*-1.;
    }
    P verschuif(int f,P q,P hint) const { return q+normaal(f,q,hint)*d; }

    static bool cirkel(const Kromme& k,P& c,P& n) {
        if (k.g!=2) return false;
        P a=k(0),m=k(.5),b=k(1);
        P u=m-a,w=b-a;
        if (norm(w)<1e-12*(1+norm(a))) { w=k(.25)-a; u=k(.75)-a; }
        double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
        if (!(std::abs(det)>1e-24*uu*ww)) return false;
        double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
        c=a+u*al+w*be;
        double R=norm(a-c);
        for (int i=1;i<16;++i) if (std::abs(norm(k(i/16.)-c)-R)>1e-9*(1+R)) return false;
        P x=kruis(a-c,m-c);
        if (!(norm(x)>1e-12*R*R)) x=kruis(a-c,k(.25)-c);
        n=een(x);
        return true;
    }
    // Cirkel door drie punten.
    static bool cirkel3(P a,P b,P q,P& c,P& n,double& R) {
        P u=b-a,w=q-a;
        double uu=dot(u,u),ww=dot(w,w),uw=dot(u,w),det=uu*ww-uw*uw;
        if (!(std::abs(det)>1e-24*uu*ww)) return false;
        double al=(ww*uu-uw*ww)/(2*det),be=(uu*ww-uw*uu)/(2*det);
        c=a+u*al+w*be;
        R=norm(a-c);
        n=een(kruis(u,w));
        return true;
    }

    // De kromme k op vlak f, verschoven: exact een cirkel of lijn als het beeld er een is, anders gepast.
    Kromme verschuif_kromme(int f,const Kromme& k) {
        const double eps=1e-6;
        auto beeld=[&](double t) {
            P hint=t<=0?k(eps):t>=1?k(1-eps):k(t);
            return verschuif(f,k(t),hint);
        };
        const P A=beeld(0),B=beeld(1);
        const double tol=1e-11*maat;
        P c,n;
        if (cirkel(k,c,n)) {
            const bool dicht=norm(k(0)-k(1))<1e-12*maat;
            P q1=beeld(dicht?.25:.5),q2=beeld(dicht?.5:.75);
            P cc,nn; double R;
            if (cirkel3(A,q1,q2,cc,nn,R)) {
                bool goed=true;
                for (int i=1;i<32 && goed;++i) {
                    P q=beeld(i/32.);
                    goed=std::abs(norm(q-cc)-R)<=tol && std::abs(dot(q-cc,nn))<=tol;
                }
                if (goed) {
                    // Linksom van A naar B door het middenbeeld.
                    P mid=beeld(.5);
                    P z=kruis(A-cc,mid-cc);
                    if (dicht || norm(z)<1e-9*R*R) z=kruis(A-cc,beeld(.25)-cc);
                    return rolbal::boog(cc,een(z),A,dicht?A:B);
                }
            }
        }
        if (k.g==1 && k.p.size()==2) {
            bool goed=true;
            for (int i=1;i<16 && goed;++i) {
                P q=beeld(i/16.),e=B-A;
                goed=norm(kruis(q-A,e))<=tol*norm(e);
            }
            if (goed) return nurbs::lijn(A,B);
        }
        const double grens=1e-10*maat;
        auto pv=rolbal::pas_graad([&](double t) { P p=beeld(t); return std::vector<double>{p.x,p.y,p.z}; },
                                  [](const std::vector<double>& a,const std::vector<double>& b) {
                                      return norm(P{a[0]-b[0],a[1]-b[1],a[2]-b[2]});
                                  },grens,7,2,512);
        if (!(pv.fout<=grens)) throw NietOndersteund("offset: verschoven rand niet binnen de grens benaderd");
        afwijking=std::max(afwijking,pv.fout);
        Kromme uit;
        uit.g=pv.g; uit.k=pv.knopen;
        for (auto& v:pv.polen) uit.p.push_back({v[0],v[1],v[2]});
        uit.w.assign(uit.p.size(),1.);
        uit.p.front()=A; uit.p.back()=B;
        return uit;
    }

    Drager evenwijdig(const Rolbal_vlak& v) const;

    Romp maak();
};

Drager Bol::evenwijdig(const Rolbal_vlak& v) const {
    Drager x=v.d;
    const double s=v.zin?d:-d;
    switch (x.soort) {
    case Drager::vlak: x.o=x.o+een(x.z)*s; break;
    case Drager::bol: case Drager::cilinder: case Drager::torus:
        x.r+=s;
        eis(x.r>0,"offset: een hol rond vlak verdwijnt (straal kleiner dan de afstand)");
        break;
    case Drager::kegel: x.r+=s/wis::cos(x.hoek); break;
    case Drager::spline: throw NietOndersteund("offset van een bol lichaam: B-splinevlak nog niet");
    }
    return x;
}

// Een hoek: vlak f in lus l op plaats i, tussen ribbe in (eindigt in het hoekpunt) en ribbe uit.
struct Hoek { int vlak,lus,plaats,in,uit,punt; };

Romp Bol::maak() {
    const int nr=int(r.randen.size());
    vlakken_van.assign(nr,{-1,-1});
    for (int f=0;f<int(r.vlakken.size());++f) for (auto& l:r.vlakken[f].lussen) for (int id:l) {
        auto& z=vlakken_van.at(std::abs(id)-1)[id>0?0:1];
        eis(z<0,"offset: ribbe twee keer in dezelfde richting gebruikt");
        z=f;
    }
    for (auto& z:vlakken_van) eis(z[0]>=0 && z[1]>=0,"offset: open schil");
    // Soort van elke ribbe uit de normalen langs haar binnenste.
    soort.assign(nr,'r');
    for (int i=0;i<nr;++i) {
        const auto& k=r.randen[i].k;
        int raak=0,bol=0;
        for (int j=1;j<16;++j) {
            double t=j/16.;
            auto [p,tv]=k.raak(t);
            P n1=normaal(vlakken_van[i][0],p,p),n2=normaal(vlakken_van[i][1],p,p);
            P x=kruis(n1,n2);
            if (norm(x)<1e-7) ++raak;
            else if (dot(x,tv)>0) ++bol;
            else throw NietOndersteund("offset: holle ribbe; de offset zonder trimmen vraagt een bol lichaam");
        }
        eis(raak==15 || bol==15,"offset: ribbe deels rakend en deels bol");
        soort[i]=raak==15?'r':'b';
    }
    for (auto& v:r.vlakken) evenwijdig(v);
    // Verschoven randen per kant; een rakende ribbe heeft één verschoven rand.
    verschoven.resize(nr);
    for (int i=0;i<nr;++i) {
        verschoven[i][0]=verschuif_kromme(vlakken_van[i][0],r.randen[i].k);
        verschoven[i][1]=soort[i]=='r'?verschoven[i][0]:verschuif_kromme(vlakken_van[i][1],r.randen[i].k);
    }
    auto rand_van=[&](int id,int f)->Kromme {
        // De verschoven rand zoals vlak f hem gebruikt (id met teken).
        const int i=std::abs(id)-1;
        const int kant=vlakken_van[i][0]==f && id>0?0:1;
        return id>0?verschoven[i][kant]:nurbs::keer(verschoven[i][kant]);
    };
    // Hoeken en de waaier om elk hoekpunt.
    std::vector<Hoek> hoeken;
    std::map<int,int> in_naar_hoek;
    for (int f=0;f<int(r.vlakken.size());++f) {
        const auto& ls=r.vlakken[f].lussen;
        for (int l=0;l<int(ls.size());++l) for (int q=0;q<int(ls[l].size());++q) {
            int a=ls[l][q],b=ls[l][(q+1)%ls[l].size()];
            const auto& e=r.randen[std::abs(a)-1];
            int v=a>0?e.b:e.a;
            in_naar_hoek[a]=int(hoeken.size());
            hoeken.push_back({f,l,q,a,b,v});
        }
    }
    auto bij=[&](int id,bool eind) {
        // Een punt van ribbe id (met teken) vlak bij haar eind of begin, als hint voor de normaal.
        const auto& k=r.randen[std::abs(id)-1].k;
        const bool kromme_eind=(id>0)==eind;
        return k(kromme_eind?1-1e-6:1e-6);
    };
    // Per hoek: normaal langs de inkomende en de uitgaande ribbe, en of het vlak daar een top heeft.
    struct Normalen { P in,uit; bool top; };
    std::vector<Normalen> nh(hoeken.size());
    for (std::size_t h=0;h<hoeken.size();++h) {
        const auto& c=hoeken[h];
        P v=r.punten[c.punt];
        nh[h].in=normaal(c.vlak,v,bij(c.in,true));
        nh[h].uit=normaal(c.vlak,v,bij(c.uit,false));
        nh[h].top=norm(nh[h].in-nh[h].uit)>1e-9;
        if (nh[h].top) {
            const auto s=r.vlakken[c.vlak].d.soort;
            eis(s==Drager::kegel || s==Drager::torus,"offset: knik in de normaal binnen een vlak");
        }
    }
    // De verschoven top van vlak f in hoek h: een cirkel om de as van het vlak, van P_in naar P_uit,
    // met het vlak links (de meridiaan van de inkomende rand staat er loodrecht op).
    std::vector<Kromme> topboog(hoeken.size());
    for (std::size_t h=0;h<hoeken.size();++h) if (nh[h].top) {
        const auto& c=hoeken[h];
        const auto& dr=r.vlakken[c.vlak].d;
        P v=r.punten[c.punt];
        P a=v+nh[h].in*d,b=v+nh[h].uit*d;
        P z=een(dr.z);
        P m=dr.o+z*dot(a-dr.o,z);
        eis(norm(a-m)>1e-9*maat,"offset: top op de as van de normaal");
        P tau=een(kruis(z,a-m));
        Kromme kin=rand_van(c.in,c.vlak);
        auto [pe,te]=kin.raak(1.);
        P links=kruis(nh[h].in,tau);
        if (dot(links,te*-1.)<0) z=z*-1.;
        topboog[h]=rolbal::boog(m,z,a,b);
    }
    // Eindboog van een buis in hoekpunt v, van v + d n1 naar v + d n2 (korter dan een halve cirkel).
    auto eindboog=[&](P v,P n1,P n2) {
        P a=v+n1*d,b=v+n2*d;
        return rolbal::boog(v,een(kruis(n1,n2)),a,b);
    };
    std::vector<Stuk> uit;
    // Verschoven vlakken.
    for (int f=0;f<int(r.vlakken.size());++f) {
        const auto& v=r.vlakken[f];
        Stuk s{evenwijdig(v),v.zin,{}};
        for (int l=0;l<int(v.lussen.size());++l) {
            auto& lus=s.lussen.emplace_back();
            for (int q=0;q<int(v.lussen[l].size());++q) {
                int id=v.lussen[l][q];
                lus.push_back(rand_van(id,f));
                const int h=in_naar_hoek.at(id);
                if (nh[h].top) lus.push_back(topboog[h]);
            }
        }
        uit.push_back(std::move(s));
    }
    // Buizen om de bolle ribben.
    for (int i=0;i<nr;++i) if (soort[i]=='b') {
        const auto& e=r.randen[i];
        P c,n;
        Drager buis;
        if (cirkel(e.k,c,n)) {
            double R=norm(e.k(0)-c);
            eis(R>d,"offset: buis om een ribbe met een kleinere kromtestraal dan de afstand");
            buis.soort=Drager::torus; buis.o=c; buis.z=n; buis.x=een(e.k(0)-c); buis.R=R; buis.r=d;
        } else if (e.k.g==1 && e.k.p.size()==2) {
            buis.soort=Drager::cilinder; buis.o=e.k(0); buis.z=een(e.k(1)-e.k(0)); buis.r=d;
            P x=kruis(buis.z,P{1,0,0});
            if (norm(x)<.5) x=kruis(buis.z,P{0,1,0});
            buis.x=een(x);
        } else throw NietOndersteund("offset: buis om een vrije ribbe nog niet");
        const int f1=vlakken_van[i][0],f2=vlakken_van[i][1];
        P a=r.punten[e.a],b=r.punten[e.b];
        P a1=normaal(f1,a,e.k(1e-6)),a2=normaal(f2,a,e.k(1e-6));
        P b1=normaal(f1,b,e.k(1-1e-6)),b2=normaal(f2,b,e.k(1-1e-6));
        Stuk s{buis,true,{}};
        s.lussen.push_back({nurbs::keer(verschoven[i][0]),eindboog(a,a1,a2),verschoven[i][1],eindboog(b,b2,b1)});
        uit.push_back(std::move(s));
    }
    // Bolstukken om de hoekpunten waar de normaal springt: de waaier rechtsom gezien van buiten.
    std::vector<char> gedaan(hoeken.size(),0);
    for (std::size_t h0=0;h0<hoeken.size();++h0) if (!gedaan[h0]) {
        std::vector<Kromme> rij;
        P som{};
        std::size_t h=h0;
        int stappen=0;
        do {
            gedaan[h]=1;
            const auto& c=hoeken[h];
            P v=r.punten[c.punt];
            som=som+nh[h].in+nh[h].uit;
            if (nh[h].top) rij.push_back(topboog[h]);
            auto it=in_naar_hoek.find(-c.uit);
            eis(it!=in_naar_hoek.end(),"offset: geen buur over een ribbe");
            const std::size_t g=std::size_t(it->second);
            eis(hoeken[g].punt==c.punt,"offset: waaier om een hoekpunt niet gesloten");
            if (soort[std::abs(c.uit)-1]=='b') rij.push_back(eindboog(v,nh[h].uit,nh[g].in));
            h=g;
            eis(++stappen<=int(hoeken.size()),"offset: waaier om een hoekpunt loopt niet rond");
        } while (h!=h0);
        if (rij.empty()) continue;
        // Een hoekpunt in een gladde keten van bolle ribben (een naad van een kegel- of cilindervlak die een cirkelribbe
        // kruist): de normalen rond het punt nemen maar twee waarden aan, de buizen sluiten er zonder knik op elkaar aan
        // en een bolstuk zou geen oppervlak hebben. Dan geen bolstuk.
        {
            std::vector<P> normalen;
            std::size_t g=h0;
            do {
                for (P x:{nh[g].in,nh[g].uit}) {
                    bool nieuw=true;
                    for (P y:normalen) nieuw=nieuw && !(x.x==y.x && x.y==y.y && x.z==y.z);
                    if (nieuw) normalen.push_back(x);
                }
                g=std::size_t(in_naar_hoek.find(-hoeken[g].uit)->second);
            } while (g!=h0);
            bool top=false;
            g=h0;
            do { top=top || nh[g].top; g=std::size_t(in_naar_hoek.find(-hoeken[g].uit)->second); } while (g!=h0);
            if (normalen.size()<=2 && !top) continue;
        }
        // Linksom van buiten: omgekeerde volgorde, elke boog omgekeerd.
        std::reverse(rij.begin(),rij.end());
        for (auto& k:rij) k=nurbs::keer(k);
        Drager bol;
        bol.soort=Drager::bol; bol.o=r.punten[hoeken[h0].punt]; bol.r=d;
        // Toets de richting: de lus draait linksom om de gemiddelde normaal.
        P opp{};
        P m=een(som);
        P vorige=rij.front()(0);
        for (auto& k:rij) for (int j=1;j<=8;++j) {
            P q=k(j/8.);
            opp=opp+kruis(vorige-bol.o,q-bol.o);
            vorige=q;
        }
        eis(dot(opp,m)>0,"offset: bolstuk om een hoekpunt verkeerd gericht");
        // Polen buiten het stuk: de evenaar door het midden van de waaier.
        bol.x=m;
        P z=kruis(m,P{0,0,1});
        if (norm(z)<.5) z=kruis(m,P{1,0,0});
        bol.z=een(z);
        // Een bolstuk dat langs de meridianen meer dan 169 graden beslaat (een spitse hoek: de waaier van normalen
        // reikt bijna of meer dan 90 graden van m), past niet in één rationaal stuk per richting. Het wordt dan een
        // waaier van sectoren vanuit m (dat binnen het bolle stuk ligt: m is een som van zijn hoekrichtingen), één per
        // rand: de rand en twee spaken (grote cirkels) naar m. Elke sector krijgt zijn eigen
        // ligging van de bol: de evenaar door zijn rand, de polen aan weerszijden ervan, zodat de sector binnen
        // 90 graden van de evenaar blijft (de spaken zijn grote cirkels, kleiner dan 90 graden).
        double hoogste=0;
        for (auto& k:rij) for (int j=0;j<=16;++j) hoogste=std::max(hoogste,std::abs(dot(k(j/16.)-bol.o,bol.z))/d);
        if (hoogste>wis::sin(84.5*3.14159265358979323846/180)) {
            const P c=bol.o+m*d;
            auto spaak=[&](P a,P b) { return rolbal::boog(bol.o,een(kruis(a-bol.o,b-bol.o)),a,b); };
            for (auto& k:rij) {
                const P a=k.p.front(),b=k.p.back();
                // De evenaar van de sector door a en het midden van de rand (een boog korter dan een halve cirkel).
                const P kn0=kruis(a-bol.o,k(.5)-bol.o);
                eis(norm(kn0)>0,"offset: rand van een bolstuk van lengte nul");
                const P kn=een(kn0);
                eis(norm(kruis(a-bol.o,c-bol.o))>1e-9*d*d && norm(kruis(b-bol.o,c-bol.o))>1e-9*d*d,
                    "offset: spaak van een bolstuk ontaardt");
                Drager s=bol;
                s.z=dot(kn,m)>0?kn:kn*-1.;
                P x=m-s.z*dot(m,s.z);
                eis(norm(x)>1e-9,"offset: sector van een bolstuk ontaardt");
                s.x=een(x);
                uit.push_back({s,true,{nurbs::Lus{k,spaak(b,c),spaak(c,a)}}});
            }
            continue;
        }
        uit.push_back({bol,true,{rij}});
    }
    Romp romp=rolbal::naai(uit);
    romp.afwijking=std::max(r.afwijking,afwijking);
    return romp;
}
}

Romp bolle_offset(const Romp& r,double d) {
    eis(d>0,"offset: een bol lichaam alleen groeien");
    Bol b(r,d);
    return b.maak();
}
}
