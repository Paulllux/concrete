#include "rolbal.h"
#include "lappen.h"
#include "schetsboog.h"
#include <cmath>
#include "wis.h"

// Extrusie van een vlakke schets met lossing, als gesloten B-rep (route rond, gereedschap voor
// de booleaanse bewerkingen):
//
//   ["extrusie", {"o": punt, "u": richting, "v": richting, "schets": [knoop, ...], "diepte": d,
//                 "lossing": graden}]
//   ["extrusie", {"o", "u", "v", "ellips": [cx, cy, a, b], "diepte", "lossing"}]
//
// De schets ligt in het vlak door o met assen u en v (loodrecht, eenheid); de extrusie gaat over d
// langs -(u x v). Knopen zoals bij de kamer: [x, y] lijn naar de volgende, [x, y, r] boog naar de
// volgende (r > 0 linksom), [x, y, r, "groot"] boog groter dan een halve cirkel. De schets loopt
// tegen de klok in om u x v. Een knoop [x, y, {"graad": g, "polen": [[x, y], ...], "knopen": [...]}]
// begint een B-spline naar de volgende knoop met die tussenpolen (knopen: de volle ingeklemde rij op
// [0, 1], zonder: gelijk verdeeld); de wand erboven is het regelvlak van de kromme en haar
// verschuiving (een vlakke contour, zoals een letter). Lossing: elke doorsnede op diepte s is de schets s tan(lossing) naar
// buiten verschoven (negatief: naar binnen); een lijn geeft een vlak onder die hoek, een boog een
// kegel, een ellips het regelvlak van de verschoven ellips (rationale B-spline, gepast tot 1e-11
// van de maat; zonder lossing exact). Met lossing moet de schets glad (G1) zijn.
namespace wkern::rolbal {
namespace {
double getal(const parameters::W& w) {
    eis(w.soort=='#',"extrusie: getal verwacht");
    return std::stod(w.s);
}
P punt(const parameters::W& w) {
    eis(w.soort=='[' && w.a.size()==3,"extrusie: punt met drie getallen verwacht");
    return {getal(w.a[0]),getal(w.a[1]),getal(w.a[2])};
}
const parameters::W& veld(const parameters::W& w,const char* naam) {
    const auto* v=w.veld(naam);
    eis(v,(std::string("extrusie: veld ontbreekt: ")+naam).c_str());
    return *v;
}
}

nurbs::Lichaam extrusie(const parameters::W& w,bool etiketten) {
    eis(w.soort=='{',"extrusie: velden verwacht");
    const P o=punt(veld(w,"o"));
    P u=punt(veld(w,"u")),v=punt(veld(w,"v"));
    eis(norm(u)>0 && norm(v)>0,"extrusie: lege richting");
    u=u/norm(u); v=v/norm(v);
    eis(std::abs(dot(u,v))<1e-12,"extrusie: u en v niet loodrecht");
    const P e=kruis(u,v)*-1.;
    const double d=getal(veld(w,"diepte"));
    eis(d>0,"extrusie: diepte moet positief zijn");
    const double graden=w.veld("lossing")?getal(veld(w,"lossing")):0;
    eis(std::abs(graden)<60,"extrusie: lossing buiten bereik");
    const double t=wis::tan(graden*3.141592653589793/180);
    auto plaats=[&](double x,double y,double s) { return o+u*x+v*y+e*s; };
    std::vector<Lap> laps;
    double maat=d;

    if (const auto* el=w.veld("ellips")) {
        eis(el->soort=='[' && el->a.size()==4,"extrusie: ellips als [cx, cy, a, b]");
        const double cx=getal(el->a[0]),cy=getal(el->a[1]),a=getal(el->a[2]),b=getal(el->a[3]);
        eis(a>0 && b>0,"extrusie: ellips met positieve halve assen");
        maat=std::max({maat,a,b});
        eis(a-d*std::abs(t)>0 || t>=0,"extrusie: lossing laat de ellips verdwijnen");
        const double tau=6.283185307179586;
        // Rand op hoogte 0 en op diepte d bij stuk k (van N), fractie x; de normaal in het vlak naar
        // buiten. De naden op de assen exact.
        const int N=t==0?4:16;
        auto rand=[&](int k,double x,bool onder) {
            if (x>=1) { k=(k+1)%N; x=0; }
            const double q=(k+x)*tau/N;
            double c=wis::cos(q),s=wis::sin(q);
            if (x==0 && (k*4)%N==0) { static const double C[4]={1,0,-1,0},S[4]={0,1,0,-1}; c=C[k*4/N]; s=S[k*4/N]; }
            double px=cx+a*c,py=cy+b*s;
            if (onder && t!=0) {
                const double nx=b*c,ny=a*s,l=wis::hypot(nx,ny);
                px+=d*t*nx/l; py+=d*t*ny/l;
            }
            return plaats(px,py,onder?d:0);
        };
        for (int k=0;k<N;++k) {
            if (t==0) {
                // Exacte kwartellips: rationale kwadratische Bézier.
                auto kwart=[&](bool onder) {
                    const double z=onder?d:0;
                    static const double C[5]={1,0,-1,0,1},S[5]={0,1,0,-1,0};
                    const double c0=C[k],s0=S[k],c1=C[k+1],s1=S[k+1];
                    const P p0=plaats(cx+a*c0,cy+b*s0,z),p2=plaats(cx+a*c1,cy+b*s1,z);
                    const P p1=plaats(cx+a*(c0+c1),cy+b*(s0+s1),z);
                    return nurbs::bezier({p0,p1,p2},{1,std::sqrt(.5),1});
                };
                laps.push_back(nurbs::regel(kwart(false),kwart(true)));
                continue;
            }
            auto f=[&](double x) {
                const P p=rand(k,x,false),r=rand(k,x,true);
                return std::vector<double>{p.x,p.y,p.z,r.x,r.y,r.z};
            };
            auto afstand=[](const std::vector<double>& x,const std::vector<double>& y) {
                return std::max(norm(P{x[0]-y[0],x[1]-y[1],x[2]-y[2]}),norm(P{x[3]-y[3],x[4]-y[4],x[5]-y[5]}));
            };
            // Eén Bézierstuk van graad 15 per zestiende: een afronding tegen dit vlak mag het stuk
            // dan polynomiaal voorbij zijn naad volgen.
            const double tol=1e-11*maat;
            auto pv=pas_graad(f,afstand,tol,15,1,1);
            eis(pv.fout<=tol,"extrusie: regelvlak van de ellips niet binnen de grens benaderd");
            nurbs::Kromme k0,k1;
            k0.g=k1.g=pv.g; k0.k=k1.k=pv.knopen;
            // De polen exact in het schetsvlak en in het vlak op diepte d.
            for (auto& x:pv.polen) {
                P a0{x[0],x[1],x[2]},a1{x[3],x[4],x[5]};
                a0=a0-e*dot(a0-o,e); a1=a1-e*(dot(a1-o,e)-d);
                k0.p.push_back(a0); k1.p.push_back(a1);
            }
            k0.w.assign(k0.p.size(),1.); k1.w.assign(k1.p.size(),1.);
            laps.push_back(nurbs::regel(k0,k1));
        }
        return lappen::naai_lappen(laps);
    }

    const auto& sch=veld(w,"schets");
    eis(sch.soort=='[' && sch.a.size()>=2,"extrusie: schets als lijst van knopen");
    struct Kn { double x,y,r=0; bool groot=false; int graad=0; std::vector<std::pair<double,double>> polen; std::vector<double> knopen; };
    std::vector<Kn> kn;
    for (auto& q:sch.a) {
        eis(q.soort=='[' && q.a.size()>=2 && q.a.size()<=4,"extrusie: knoop als [x, y] of [x, y, r]");
        Kn k{getal(q.a[0]),getal(q.a[1])};
        if (q.a.size()==3 && q.a[2].soort=='{') {
            const auto& sp=q.a[2];
            k.graad=int(getal(veld(sp,"graad")));
            eis(k.graad>=1 && k.graad<=9,"extrusie: graad van een B-spline 1..9");
            for (auto& p:veld(sp,"polen").a) {
                eis(p.soort=='[' && p.a.size()==2,"extrusie: pool als [x, y]");
                k.polen.push_back({getal(p.a[0]),getal(p.a[1])});
                maat=std::max({maat,std::abs(k.polen.back().first),std::abs(k.polen.back().second)});
            }
            const std::size_t n=k.polen.size()+2;
            eis(n>=std::size_t(k.graad+1),"extrusie: te weinig polen voor de graad");
            if (const auto* kk=sp.veld("knopen")) for (auto& x:kk->a) k.knopen.push_back(getal(x));
            else {
                k.knopen.assign(k.graad+1,0.);
                const std::size_t binnen=n-k.graad-1;
                for (std::size_t i=1;i<=binnen;++i) k.knopen.push_back(double(i)/double(binnen+1));
                k.knopen.insert(k.knopen.end(),k.graad+1,1.);
            }
            eis(k.knopen.size()==n+k.graad+1 && k.knopen.front()==0 && k.knopen.back()==1,
                "extrusie: knopen van een B-spline: ingeklemd op [0, 1], aantal polen + graad + 1");
            for (std::size_t i=1;i<k.knopen.size();++i) eis(k.knopen[i]>=k.knopen[i-1],"extrusie: dalende knopen");
        } else {
            if (q.a.size()>=3) k.r=getal(q.a[2]);
            if (q.a.size()==4) { eis(q.a[3].s=="groot","extrusie: vierde veld van een knoop is \"groot\""); k.groot=true; }
        }
        kn.push_back(k);
        maat=std::max({maat,std::abs(k.x),std::abs(k.y)});
    }
    const std::size_t n=kn.size();
    // Eerst per element de richtingen (G1-toets) en de normaal naar buiten in begin en eind; dan
    // de hoekpunten op diepte d één keer per knoop, zodat buurvlakken hun regellijn exact delen.
    struct El { double mx=0,my=0,r=0,zin=0; std::pair<double,double> rb,re; };
    std::vector<El> el(n);
    for (std::size_t i=0;i<n;++i) {
        const Kn& a=kn[i];
        const Kn& b=kn[(i+1)%n];
        const double dx=b.x-a.x,dy=b.y-a.y,L=wis::hypot(dx,dy);
        if (a.graad) {
            eis(t==0,"extrusie: lossing met een B-spline in de schets niet ondersteund");
            auto richting=[](double x0,double y0,double x1,double y1) {
                const double l=wis::hypot(x1-x0,y1-y0);
                eis(l>0,"extrusie: samenvallende polen aan het eind van een B-spline");
                return std::pair<double,double>{(x1-x0)/l,(y1-y0)/l};
            };
            const auto p0=a.polen.empty()?std::pair<double,double>{b.x,b.y}:a.polen.front();
            const auto p1=a.polen.empty()?std::pair<double,double>{a.x,a.y}:a.polen.back();
            el[i].rb=richting(a.x,a.y,p0.first,p0.second);
            el[i].re=richting(p1.first,p1.second,b.x,b.y);
            continue;
        }
        eis(L>1e-12*maat,"extrusie: twee gelijke knopen");
        if (a.r==0) { el[i].rb=el[i].re={dx/L,dy/L}; continue; }
        const double r=std::abs(a.r);
        eis(L<=2*r*(1+1e-12),"extrusie: boog korter dan zijn koorde");
        // Middelpunt links van de koorde voor een linksom boog kleiner dan een halve cirkel; exact op de invoer waar
        // het rationaal is (schetsboog.h), zodat de drager (cilinder) precies op de bedoelde as ligt.
        const double links=(a.r>0)!=a.groot?1:-1;
        El& e=el[i];
        const auto m=schetsboog::middelpunt(a.x,a.y,b.x,b.y,r,links);
        if (!m.korter) { e.mx=m.mx; e.my=m.my; }
        else { e.mx=(a.x+b.x)/2; e.my=(a.y+b.y)/2; } // binnen de toets hierboven: een halve cirkel
        e.r=r; e.zin=a.r>0?1:-1;
        auto raak=[&](double px,double py) { return std::pair<double,double>{-(py-e.my)/r*e.zin,(px-e.mx)/r*e.zin}; };
        e.rb=raak(a.x,a.y); e.re=raak(b.x,b.y);
        // Linksom boog: buiten = weg van het middelpunt; rechtsom: naar het middelpunt toe.
        eis(r+e.zin*d*t>0,"extrusie: lossing laat een boog verdwijnen");
    }
    if (t!=0) for (std::size_t i=0;i<n;++i) {
        auto [x0,y0]=el[i].re;
        auto [x1,y1]=el[(i+1)%n].rb;
        eis(std::abs(x0*y1-x1*y0)<1e-9 && x0*x1+y0*y1>0,"extrusie: schets met lossing moet glad (G1) zijn");
    }
    std::vector<P> J0(n),J1(n);
    for (std::size_t k=0;k<n;++k) {
        // Normaal naar buiten (rechts van de looprichting), gemiddeld over beide elementen.
        auto [x0,y0]=el[(k+n-1)%n].re;
        auto [x1,y1]=el[k].rb;
        double nx=(y0+y1)/2,ny=-(x0+x1)/2;
        const double l=wis::hypot(nx,ny);
        if (l>0) { nx/=l; ny/=l; }
        J0[k]=plaats(kn[k].x,kn[k].y,0);
        J1[k]=t==0?plaats(kn[k].x,kn[k].y,d):plaats(kn[k].x+d*t*nx,kn[k].y+d*t*ny,d);
    }
    auto vast=[](nurbs::Kromme k,P a,P b) { k.p.front()=a; k.p.back()=b; return k; };
    // Exacte drager per wand voor STEP: een lijn geeft een vlak, een boog zonder lossing een
    // cilinder (met lossing een kegel, die blijft een B-spline). Index = lap = veld na het naaien.
    struct Etiket { int soort=-1; P c,as; double r=0; };
    std::vector<Etiket> etiket;
    for (std::size_t i=0;i<n;++i) {
        const std::size_t j=(i+1)%n;
        const El& e=el[i];
        if (kn[i].graad) {
            nurbs::Kromme k0{kn[i].graad,kn[i].knopen,{},{}},k1=k0;
            k0.p.push_back(J0[i]); k1.p.push_back(J1[i]);
            for (auto [x,y]:kn[i].polen) { k0.p.push_back(plaats(x,y,0)); k1.p.push_back(plaats(x,y,d)); }
            k0.p.push_back(J0[j]); k1.p.push_back(J1[j]);
            k0.w.assign(k0.p.size(),1.); k1.w.assign(k1.p.size(),1.);
            laps.push_back(nurbs::regel(k0,k1));
            etiket.emplace_back();
            continue;
        }
        if (e.r==0) {
            laps.push_back(nurbs::regel(nurbs::lijn(J0[i],J0[j]),nurbs::lijn(J1[i],J1[j])));
            etiket.push_back({0});
            continue;
        }
        const P as=kruis(u,v)*e.zin;
        const P c0=plaats(e.mx,e.my,0),c1=plaats(e.mx,e.my,d);
        const double r1=e.r+e.zin*d*t;
        auto naar=[&](P c,P q,double rr) { const P w=q-c; return c+w*(rr/norm(w)); };
        // Zonder lossing liggen de knopen exact op de boog: de middelpool als snijpunt van de raaklijnen (schetsboog).
        auto k0=vast(t==0?schetsboog(c0,as,J0[i],J0[j]):boog(c0,as,naar(c0,J0[i],e.r),naar(c0,J0[j],e.r)),J0[i],J0[j]);
        auto k1=vast(t==0?schetsboog(c1,as,J1[i],J1[j]):boog(c1,as,naar(c1,J1[i],r1),naar(c1,J1[j],r1)),J1[i],J1[j]);
        laps.push_back(nurbs::regel(k0,k1));
        if (t==0) etiket.push_back({1,c0,as,e.r});
        else etiket.emplace_back();
    }
    auto g=lappen::naai_lappen(laps);
    // naai_lappen voegt de lappen in volgorde toe (de sluitvlakken daarna).
    for (std::size_t i=0;etiketten && i<etiket.size() && i<g.velden.size();++i) {
        const Etiket& x=etiket[i];
        if (x.soort<0) continue;
        auto& veld=g.velden[i];
        const auto J=veld.lap(.5,.5);
        const P n=kruis(J.du,J.dv)*(veld.om?-1.:1.);
        if (!(norm(n)>0)) continue;
        auto a=std::make_shared<nurbs::Analytisch>();
        if (x.soort==0) {
            a->soort=0; a->o=J.p; a->z=n/norm(n); a->x=J.du/norm(J.du); a->zin=true;
        } else {
            a->soort=1; a->o=x.c; a->z=x.as/norm(x.as); a->r=x.r;
            const P w=J.p-x.c-a->z*dot(J.p-x.c,a->z);
            a->x=w/norm(w);
            a->zin=dot(n,w)>0;
        }
        veld.analytisch=a;
    }
    return g;
}
}
