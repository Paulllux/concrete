// Bouwer vlak voor vlak (Allplan BRep3DBuilder, zie concrete.h): hoekpunten, ribben, vlakken met hun
// drager en lussen, met een geldigheidscontrole. De rand wordt een romp (rolbal::Romp: dragers, rationale
// randen, lussen) en die wordt, zoals bij het lezen van STEP, de algemene B-rep (rolbal::lichaam):
// vlakke vlakken direct, gekromde vlakken als exacte rationale lap met de analytische drager als etiket.
//
// Exact, niet tolerant: elke ribbe begint en eindigt precies in haar hoekpunten (de kromme wordt tussen
// de hoekpunten gemaakt of op hun voetpunten geknipt) en moet op de dragers van haar twee vlakken liggen
// tot op de afrondgrens (1e-10 van de maat van het lichaam). Ligt iets verder, dan weigert klaar() met
// de reden: herstellen hoort bij het inlezen (één keer, uit de dragers), niet in de kern.
#include "concrete_pariteit.h"
#include "../src/wis.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace concrete {
using namespace pariteit;
namespace rb=wkern::rolbal;
namespace {
using wkern::pi_d;

std::string nr(int i) { return std::to_string(i); }
std::string mm(double x) { char b[40]; std::snprintf(b,sizeof b,"%.3g",x); return b; }

// Willekeurige eenheidsvector loodrecht op n (of de gegeven x, loodrecht gemaakt).
P loodrecht(P n,P x) {
    P r=min(x,maal(n,inp(x,n)));
    if (lengte(r)>1e-12*(1+lengte(x))) return maal(r,1/lengte(r));
    const P h=std::abs(n.x)<.9?P{1,0,0}:P{0,1,0};
    return eenheid(uitp(h,n),"bouwer");
}

// Knopen op [k0, k1] naar [0, 1]; ingeklemd (graad + 1 gelijke eindknopen).
std::vector<double> genormeerd(int g,const std::vector<double>& k,std::size_t n,const std::string& wat) {
    eis(g>=1 && g<=15,wat+": graad "+nr(g)+" buiten 1..15");
    eis(n>std::size_t(g) && k.size()==n+std::size_t(g)+1,wat+": "+nr(int(k.size()))+" knopen voor "+nr(int(n))+" polen van graad "+nr(g));
    for (std::size_t i=1;i<k.size();++i) eis(k[i]>=k[i-1],wat+": knopen niet stijgend");
    const double a=k.front(),b=k.back();
    eis(b>a,wat+": leeg knoopinterval");
    for (int i=0;i<=g;++i) eis(k[std::size_t(i)]==a && k[k.size()-1-std::size_t(i)]==b,wat+": niet ingeklemd (periodiek of open knoopvector)");
    std::vector<double> r;
    for (double x:k) r.push_back(x==a?0.:x==b?1.:(x-a)/(b-a));
    return r;
}

// Ellipsboog tegen de klok in om z van p naar q (p == q: volledig); halve assen a langs x en c.
nurbs::Kromme ellipsboog(NP o,NP z,NP x,double a,double c,NP p,NP q) {
    const NP y=wkern::vrij11::kruis(z,x);
    auto naar=[&](NP v) { NP d=v-o; return NP{wkern::vrij11::dot(d,x)/a,wkern::vrij11::dot(d,y)/c,0}; };
    auto terug=[&](NP u) { return o+x*(a*u.x)+y*(c*u.y); };
    nurbs::Kromme k=rb::boog({0,0,0},{0,0,1},naar(p),naar(q));
    for (auto& v:k.p) v=terug(v);
    k.p.front()=p; k.p.back()=q;
    return k;
}

// Dichtste parameter op een kromme: rooster, dan Newton met exacte tweede afgeleide uit raak() in twee punten.
double voet_op(const nurbs::Kromme& k,NP q) {
    double t=rb::dichtst(k,q);
    for (int i=0;i<30;++i) {
        auto [p,d]=k.raak(t);
        const double h=1e-7*(t<.5?1:-1);
        auto [p2,d2]=k.raak(t+h);
        const NP dd=(d2-d)/h;
        const double f=wkern::vrij11::dot(p-q,d),df=wkern::vrij11::dot(d,d)+wkern::vrij11::dot(p-q,dd);
        if (!(std::abs(df)>0)) break;
        const double nt=std::clamp(t-f/df,0.,1.);
        if (std::abs(nt-t)<1e-16) { t=nt; break; }
        t=nt;
    }
    return t;
}

// De drager van de kern (rolbal::Drager).
rb::Drager drager(const DragerVorm& d,const std::string& wat) {
    rb::Drager r;
    if (d.soort==VlakSoort::bspline) {
        r.soort=rb::Drager::spline;
        auto& l=r.lap;
        eis(!d.polen.empty() && !d.polen.front().empty(),wat+": B-spline zonder polen");
        const std::size_t nu=d.polen.size(),nv=d.polen.front().size();
        l.gu=d.graad_u; l.gv=d.graad_v;
        l.ku=genormeerd(d.graad_u,d.knopen_u,nu,wat+" (u)");
        l.kv=genormeerd(d.graad_v,d.knopen_v,nv,wat+" (v)");
        for (std::size_t i=0;i<nu;++i) {
            eis(d.polen[i].size()==nv,wat+": onregelmatig polennet");
            auto& rij=l.p.emplace_back();
            auto& gew=l.w.emplace_back();
            for (std::size_t j=0;j<nv;++j) {
                rij.push_back(np(d.polen[i][j]));
                const double w=d.gewichten.empty()?1.:d.gewichten.at(i).at(j);
                eis(w>0 && std::isfinite(w),wat+": gewicht niet positief");
                gew.push_back(w);
            }
        }
        vang(wat,[&]{ l.toets(); return 0; });
        return r;
    }
    const P z=eenheid(d.as,(wat+" (as)").c_str());
    r.o=np(d.o); r.z=np(z); r.x=np(loodrecht(z,d.x));
    switch (d.soort) {
    case VlakSoort::vlak: r.soort=rb::Drager::vlak; break;
    case VlakSoort::cilinder:
        eis(d.straal>0,wat+": cilinder zonder straal");
        r.soort=rb::Drager::cilinder; r.r=d.straal; break;
    case VlakSoort::kegel:
        eis(d.halve_hoek>-90 && d.halve_hoek<90 && d.halve_hoek!=0,wat+": halve tophoek buiten (-90, 90) of nul");
        eis(d.straal>=0,wat+": kegel met negatieve straal");
        r.soort=rb::Drager::kegel; r.r=d.straal; r.hoek=d.halve_hoek*pi_d/180; break;
    case VlakSoort::bol:
        eis(d.straal>0,wat+": bol zonder straal");
        r.soort=rb::Drager::bol; r.r=d.straal; break;
    case VlakSoort::torus:
        eis(d.straal>0 && d.grote_straal>0,wat+": torus zonder stralen");
        r.soort=rb::Drager::torus; r.r=d.straal; r.R=d.grote_straal; break;
    default: eis(false,wat+": onbekende drager");
    }
    return r;
}

double afstand(const rb::Drager& d,NP q) {
    NP n;
    const NP v=d.voet(q,n,q);
    return wkern::vrij11::norm(v-q);
}
}

int Bouwer::hoekpunt(P p) {
    eis(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z),"bouwer: hoekpunt niet eindig");
    punten_.push_back(p);
    return int(punten_.size())-1;
}
int Bouwer::ribbe(int van,int naar,const RibbeVorm& v) {
    eis(van>=0 && naar>=0 && std::size_t(van)<punten_.size() && std::size_t(naar)<punten_.size(),"bouwer: ribbe met onbekend hoekpunt");
    eis(van!=naar || v.soort!=RibbeVorm::lijn,"bouwer: gesloten rechte ribbe");
    ribben_.push_back({van,naar,v});
    return int(ribben_.size());
}
int Bouwer::vlak(const DragerVorm& d,bool zin) {
    vlakken_.push_back({d,zin,{}});
    return int(vlakken_.size())-1;
}
void Bouwer::lus(int v,const std::vector<int>& r) {
    eis(v>=0 && std::size_t(v)<vlakken_.size(),"bouwer: lus bij onbekend vlak");
    eis(!r.empty(),"bouwer: lege lus");
    for (int i:r) eis(i!=0 && std::size_t(std::abs(i))<=ribben_.size(),"bouwer: lus met onbekende ribbe "+nr(i));
    vlakken_[std::size_t(v)].lussen.push_back(r);
}
double Bouwer::grens() const {
    P lo{1e300,1e300,1e300},hi{-1e300,-1e300,-1e300};
    for (auto& p:punten_) {
        lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
        hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
    }
    const double m=punten_.empty()?1.:lengte(min(hi,lo));
    return 1e-10*std::max(1.,m);
}

namespace {
// De romp en de lijst met problemen.
struct Opbouw {
    rb::Romp romp;
    std::vector<std::string> fout;
    int naden=0;
};

// Naadribben: een ribbe die in dezelfde lus heen en terug loopt (een cilindermantel met naad, zoals uit
// een omzetting of OCCT) valt weg; de lus wordt er twee: A n B -n C -> (C A) en (B). Zo is een mantel met
// naad een band met twee lussen, zoals Parasolid en de kern hem kennen.
std::vector<std::vector<int>> zonder_naden(std::vector<std::vector<int>> lussen,int& naden) {
    for (bool meer=true;meer;) {
        meer=false;
        for (std::size_t l=0;l<lussen.size() && !meer;++l) {
            const std::vector<int> lus=lussen[l];
            for (std::size_t i=0;i<lus.size() && !meer;++i)
                for (std::size_t j=i+1;j<lus.size();++j) if (lus[j]==-lus[i]) {
                    std::vector<int> b(lus.begin()+std::ptrdiff_t(i)+1,lus.begin()+std::ptrdiff_t(j));
                    std::vector<int> ca(lus.begin()+std::ptrdiff_t(j)+1,lus.end());
                    ca.insert(ca.end(),lus.begin(),lus.begin()+std::ptrdiff_t(i));
                    lussen.erase(lussen.begin()+std::ptrdiff_t(l));
                    if (!ca.empty()) lussen.push_back(ca);
                    if (!b.empty()) lussen.push_back(b);
                    ++naden;
                    meer=true;
                    break;
                }
        }
    }
    return lussen;
}

// De as van een bol is vrij: kies er een waarvan de polen ver van de rand liggen (een halve bol uit Parasolid
// heeft zijn polen soms precies op de randcirkel). Kandidaten: de gegeven as, de x-as, de derde as en de
// normalen van de cirkelribben van het vlak; de beste is die met de grootste kleinste afstand van de rand
// tot de as (bij gelijke stand de eerste).
void kies_bolas(rb::Vlak& w,const rb::Romp& r,const std::vector<std::pair<std::pair<int,int>,RibbeVorm>>& ribben) {
    // Volgorde: de gegeven as, dan de normalen van de cirkelribben (dan is de rand exact een breedtecirkel),
    // dan de andere assen van de drager.
    std::vector<NP> as{w.d.z};
    std::vector<NP> q;
    for (auto& lus:w.lussen) for (int id:lus) {
        const auto& k=r.randen[std::size_t(std::abs(id)-1)].k;
        for (int i=0;i<16;++i) q.push_back(k(i/16.));
        const auto& v=ribben[std::size_t(std::abs(id)-1)].second;
        if (v.soort==RibbeVorm::cirkel && lengte(v.as)>0) as.push_back(np(maal(v.as,1/lengte(v.as))));
    }
    as.push_back(w.d.x);
    as.push_back(wkern::vrij11::kruis(w.d.z,w.d.x));
    double beste=-1;
    NP keus=w.d.z;
    for (auto a:as) {
        double m=1e300;
        for (auto p:q) {
            const NP d=p-w.d.o;
            m=std::min(m,wkern::vrij11::norm(d-a*wkern::vrij11::dot(d,a)));
        }
        if (m>beste*(1+1e-9)) { beste=m; keus=a; }
    }
    if (!(keus==w.d.z)) {
        w.d.z=keus;
        w.d.x=np(loodrecht(cp(keus),cp(w.d.x)));
    }
}
}

static Opbouw opbouw(const std::vector<P>& punten,
                     const std::vector<std::pair<std::pair<int,int>,RibbeVorm>>& ribben,
                     const std::vector<std::pair<std::pair<DragerVorm,bool>,std::vector<std::vector<int>>>>& vlakken,
                     double tol) {
    Opbouw o;
    auto& r=o.romp;
    for (auto& p:punten) r.punten.push_back(np(p));
    // Ribben: de kromme precies van hoekpunt tot hoekpunt.
    for (std::size_t i=0;i<ribben.size();++i) {
        const auto& [vn,v]=ribben[i];
        const int a=vn.first,b=vn.second;
        const NP pa=r.punten[std::size_t(a)],pb=r.punten[std::size_t(b)];
        const std::string wat="ribbe "+nr(int(i+1));
        nurbs::Kromme k;
        try {
            switch (v.soort) {
            case RibbeVorm::lijn:
                eis(wkern::vrij11::norm(pb-pa)>tol,wat+": lijn tussen samenvallende hoekpunten");
                k=nurbs::lijn(pa,pb);
                break;
            case RibbeVorm::cirkel:
            case RibbeVorm::ellips: {
                const P n=eenheid(v.as,(wat+" (normaal)").c_str());
                const bool cirkel=v.soort==RibbeVorm::cirkel;
                const double a1=v.straal,a2=cirkel?v.straal:v.kleine_straal;
                eis(a1>0 && a2>0,wat+": straal niet positief");
                const P x=loodrecht(n,v.x);
                const P y=uitp(n,x);
                for (int h:{a,b}) {
                    const P d=min(punten[std::size_t(h)],v.o);
                    const double ex=inp(d,x)/a1,ey=inp(d,y)/a2;
                    const double fout=std::max(std::abs(inp(d,n)),std::abs(std::sqrt(ex*ex+ey*ey)-1)*a1);
                    eis(fout<=tol,wat+": hoekpunt "+nr(h)+" "+mm(fout)+" mm naast de "+(cirkel?"cirkel":"ellips"));
                }
                k=cirkel?rb::boog(np(v.o),np(n),pa,pb):ellipsboog(np(v.o),np(n),np(x),a1,a2,pa,pb);
                k.p.front()=pa; k.p.back()=pb;
                break;
            }
            case RibbeVorm::spline: {
                eis(!v.polen.empty(),wat+": spline zonder polen");
                nurbs::Kromme s;
                s.g=v.graad;
                s.k=genormeerd(v.graad,v.knopen,v.polen.size(),wat);
                for (auto& p:v.polen) s.p.push_back(np(p));
                if (v.gewichten.empty()) s.w.assign(s.p.size(),1.);
                else {
                    eis(v.gewichten.size()==v.polen.size(),wat+": gewichten en polen ongelijk");
                    for (double w:v.gewichten) { eis(w>0 && std::isfinite(w),wat+": gewicht niet positief"); s.w.push_back(w); }
                }
                if (a==b) {
                    const double f=std::max(wkern::vrij11::norm(s.p.front()-pa),wkern::vrij11::norm(s.p.back()-pa));
                    eis(f<=tol,wat+": gesloten spline begint of eindigt "+mm(f)+" mm naast haar hoekpunt");
                    k=s;
                } else {
                    const double ta=voet_op(s,pa),tb=voet_op(s,pb);
                    const double fa=wkern::vrij11::norm(s(ta)-pa),fb=wkern::vrij11::norm(s(tb)-pb);
                    eis(fa<=tol && fb<=tol,wat+": hoekpunt "+mm(std::max(fa,fb))+" mm naast de spline");
                    eis(std::abs(tb-ta)>1e-12,wat+": hoekpunten op dezelfde plaats van de spline");
                    k=ta<tb?rb::deelkromme(s,ta,tb):nurbs::keer(rb::deelkromme(s,tb,ta));
                }
                k.p.front()=pa; k.p.back()=pb;
                break;
            }
            }
        } catch (const std::exception& e) {
            o.fout.push_back(e.what());
            k=nurbs::lijn(pa,a==b?pa+NP{1,0,0}:pb); // plaatsvervanger: de controle gaat door
        }
        r.randen.push_back({a,b,k});
    }
    // Gebruik: elke ribbe precies één keer in elke zin; lussen aaneengesloten.
    std::vector<int> heen(ribben.size(),0),terug(ribben.size(),0);
    for (std::size_t f=0;f<vlakken.size();++f) {
        const auto& lussen=vlakken[f].second;
        if (lussen.empty()) o.fout.push_back("vlak "+nr(int(f))+": geen lussen");
        for (std::size_t l=0;l<lussen.size();++l) {
            const auto& lus=lussen[l];
            for (std::size_t j=0;j<lus.size();++j) {
                const int id=lus[j],nid=lus[(j+1)%lus.size()];
                auto& e=r.randen[std::size_t(std::abs(id)-1)];
                auto& en=r.randen[std::size_t(std::abs(nid)-1)];
                (id>0?heen:terug)[std::size_t(std::abs(id)-1)]++;
                const int eind=id>0?e.b:e.a,begin=nid>0?en.a:en.b;
                if (eind!=begin) o.fout.push_back("vlak "+nr(int(f))+" lus "+nr(int(l))+": ribbe "+nr(id)+" sluit niet aan op ribbe "+nr(nid));
            }
        }
    }
    for (std::size_t i=0;i<ribben.size();++i)
        if (heen[i]!=1 || terug[i]!=1)
            o.fout.push_back("ribbe "+nr(int(i+1))+": "+nr(heen[i])+" keer heen en "+nr(terug[i])+" keer terug gebruikt (verwacht 1 en 1)");
    // Dragers, en elke ribbe op de dragers van haar vlakken.
    for (std::size_t f=0;f<vlakken.size();++f) {
        const std::string wat="vlak "+nr(int(f));
        rb::Vlak w;
        try { w.d=drager(vlakken[f].first.first,wat); }
        catch (const std::exception& e) { o.fout.push_back(e.what()); continue; }
        w.zin=vlakken[f].first.second;
        w.lussen=vlakken[f].second;
        double slechtst=0;
        int welke=0;
        for (auto& lus:w.lussen) for (int id:lus) {
            const auto& k=r.randen[std::size_t(std::abs(id)-1)].k;
            int vakken=0;
            for (std::size_t j=1;j<k.k.size();++j) vakken+=k.k[j]>k.k[j-1];
            const int n=std::max(16,8*vakken);
            for (int j=0;j<=n;++j) {
                double d=0;
                try { d=afstand(w.d,k(double(j)/n)); }
                catch (const std::exception&) { d=INFINITY; }
                if (!(d<=slechtst)) { slechtst=d; welke=id; }
            }
        }
        if (!(slechtst<=tol)) o.fout.push_back(wat+": ribbe "+nr(std::abs(welke))+" ligt "+mm(slechtst)+" mm naast de drager (grens "+mm(tol)+" mm)");
        w.lussen=zonder_naden(std::move(w.lussen),o.naden);
        if (w.d.soort==rb::Drager::bol) kies_bolas(w,r,ribben);
        r.vlakken.push_back(std::move(w));
    }
    return o;
}

std::vector<std::string> Bouwer::controle() const {
    std::vector<std::pair<std::pair<int,int>,RibbeVorm>> rb_;
    for (auto& e:ribben_) rb_.push_back({{e.van,e.naar},e.vorm});
    std::vector<std::pair<std::pair<DragerVorm,bool>,std::vector<std::vector<int>>>> vl;
    for (auto& v:vlakken_) vl.push_back({{v.drager,v.zin},v.lussen});
    auto o=opbouw(punten_,rb_,vl,grens());
    if (vlakken_.empty()) o.fout.push_back("geen vlakken");
    return o.fout;
}

Lichaam Bouwer::klaar() const {
    std::vector<std::pair<std::pair<int,int>,RibbeVorm>> rb_;
    for (auto& e:ribben_) rb_.push_back({{e.van,e.naar},e.vorm});
    std::vector<std::pair<std::pair<DragerVorm,bool>,std::vector<std::vector<int>>>> vl;
    for (auto& v:vlakken_) vl.push_back({{v.drager,v.zin},v.lussen});
    auto o=opbouw(punten_,rb_,vl,grens());
    eis(!vlakken_.empty(),"bouwer: geen vlakken");
    if (!o.fout.empty()) throw Fout("bouwer: "+o.fout.front()+(o.fout.size()>1?" (en "+nr(int(o.fout.size()-1))+" meer)":""));
    auto g=vang("bouwer",[&]{ return rb::lichaam(o.romp); });
    auto l=vang("bouwer",[&]{ return vrij_lichaam(std::move(g)); });
    // Oriëntatie uit de kwadratuur (niet uit een net: dat kan op zichzelf weigeren).
    const auto& s=vorm(l,"bouwer");
    double inhoud=0;
    try { inhoud=s.meet_en_trianguleer(false).m.v; }
    catch (const std::exception& e) {
        if (std::string(e.what()).find("positief volume")==std::string::npos) throw Fout(std::string("bouwer: ")+e.what());
    }
    eis(inhoud>0,"bouwer: vlakken naar binnen gericht (negatieve inhoud)");
    return l;
}

Massa massa_kwadratuur(const Lichaam& l) {
    eis(!l.leeg(),"massa: leeg lichaam");
    const auto& t=*l.toestand();
    if (t.brep || t.model) return l.massa();
    eis(!t.open,"massa: open vlakkenlichaam");
    const auto& g=*t.schil;
    Massa m;
    vang("massa",[&]{
        const auto b=g.meet_en_trianguleer(false);
        m.volume=b.m.v; m.oppervlakte=b.m.a; m.volume_fout=b.m.dv+g.afwijking*b.m.a; m.oppervlakte_fout=b.m.da; // afwijking: benaderde vlakken en gepaste snijlijnen
        const auto q=g.moment();
        m.zwaartepunt={q.x/m.volume,q.y/m.volume,q.z/m.volume};
        m.exact=false; // traagheid niet berekend
        return 0;
    });
    return m;
}

} // namespace concrete
